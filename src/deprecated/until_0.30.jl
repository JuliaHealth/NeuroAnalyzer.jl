# Old names of functions renamed in 0.29: they show a warning and call the new function. Only
# functions whose arguments and results are compatible with the new ones; functions replaced by
# avg_measures() (amp_at(), avgamp_at(), maxamp_at(), minamp_at(), erp_auc()) and by info()
# (channel_info(), channel_stats(), describe(), epoch_stats()) return the same values as before.
#
# The file is not loaded from version 0.30 on (see NeuroAnalyzer.jl).

export add_label
export add_label!
export add_note
export add_markers
export add_markers!
export add_note!
export amp_at
export append_channel
export append_channel!
export append_epoch
export append_epoch!
export avgamp_at
export channel_info
export channel_stats
export delete_note
export delete_note!
export delete_pair
export delete_pair!
export describe
export edit_channel
export edit_channel!
export edit_locs
export edit_locs!
export edit_marker
export edit_marker!
export epoch_stats
export erp_auc
export erp_gfp
export erp_gfp_norm
export erp_peaks
export header
export insert_channel
export insert_channel!
export join_epoch
export join_epoch!
export locs_details
export maxamp_at
export mep_peaks
export minamp_at
export plot_erp
export plot_erp_stack
export plot_erp_topo
export plot_mep
export plot_mep_stack
export plot_study_erp
export rename_channel
export rename_channel!
export replace_channel
export replace_channel!
export set_channel_type
export set_channel_type!
export set_locs_coord
export set_locs_coord!
export study_average
export study_erp
export to_df
export view_header
export view_marker
export view_note

"""
    add_label(obj; <keyword arguments>)

Deprecated, use `edit(obj, :channels; clabels = clabels)`.
"""
function add_label(obj::NA.NEURO; clabels::Vector{String})::NA.NEURO
    _deprecated("add_label", "edit(obj, :channels; clabels = clabels)")
    return edit(obj, :channels; clabels)
end

"""
    add_label!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :channels; clabels = clabels)`.
"""
function add_label!(obj::NA.NEURO; clabels::Vector{String})::Nothing
    _deprecated("add_label!", "edit!(obj, :channels; clabels = clabels)")
    return edit!(obj, :channels; clabels)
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

Deprecated, use `plot(obj)` or `plot_avg(t, s)` (the same arguments).
"""
function plot_erp(args...; kwargs...)
    _deprecated("plot_erp", length(args) > 1 ? "plot_avg(t, s)" : "plot(obj)")
    return length(args) > 1 ? plot_avg(args...; kwargs...) : _plot_avg(args...; kwargs...)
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

Deprecated, use `plot(obj)` or `plot_avg(t, s)`: MEP pulses are epochs, which are averaged first (`average_epochs()`).
"""
function plot_mep(args...; kwargs...)
    _deprecated("plot_mep", length(args) > 1 ? "plot_avg(t, s)" : "plot(obj)")
    return length(args) > 1 ? plot_avg(args...; kwargs...) : _plot_avg(args...; kwargs...)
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

Deprecated, use `plot(study, :avg)` (the same arguments).
"""
function plot_study_erp(args...; kwargs...)
    _deprecated("plot_study_erp", "plot(study, :avg)")
    return _plot_study_avg(args...; kwargs...)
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

"""
    add_note(obj; <keyword arguments>)

Deprecated, use `edit(obj, :header; note = note)`.
"""
function add_note(obj::NA.NEURO; note::String)::NA.NEURO
    _deprecated("add_note", "edit(obj, :header; note = note)")
    return edit(obj, :header; note)
end

"""
    add_note!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :header; note = note)`.
"""
function add_note!(obj::NA.NEURO; note::String)::Nothing
    _deprecated("add_note!", "edit!(obj, :header; note = note)")
    return edit!(obj, :header; note)
end

"""
    delete_note(obj)

Deprecated, use `edit(obj, :header; note = "")`.
"""
function delete_note(obj::NA.NEURO)::NA.NEURO
    _deprecated("delete_note", "edit(obj, :header; note = \"\")")
    return edit(obj, :header; note = "")
end

"""
    delete_note!(obj)

Deprecated, use `edit!(obj, :header; note = "")`.
"""
function delete_note!(obj::NA.NEURO)::Nothing
    _deprecated("delete_note!", "edit!(obj, :header; note = \"\")")
    return edit!(obj, :header; note = "")
end

"""
    edit_channel(obj; <keyword arguments>)

Deprecated, use `edit(obj, :channels; ch = ch, name = name, type = type)`.
"""
function edit_channel(obj::NA.NEURO; ch::String, field::Symbol, value::String)::NA.NEURO
    k = field === :label ? "name" : "type"
    _deprecated("edit_channel", "edit(obj, :channels; ch = ch, $k = value)")
    isempty(value) && throw(ArgumentError("value cannot be empty."))
    _check_var(field, [:channel_type, :label], "field")
    ch = labels(obj)[_single_channel(obj, ch)]
    field === :label && return edit(obj, :channels; ch, name = value)
    return edit(obj, :channels; ch, type = value)
end

"""
    edit_channel!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :channels; ch = ch, name = name, type = type)`.
"""
function edit_channel!(obj::NA.NEURO; ch::String, field::Symbol, value::String)::Nothing
    k = field === :label ? "name" : "type"
    _deprecated("edit_channel!", "edit!(obj, :channels; ch = ch, $k = value)")
    isempty(value) && throw(ArgumentError("value cannot be empty."))
    _check_var(field, [:channel_type, :label], "field")
    ch = labels(obj)[_single_channel(obj, ch)]
    field === :label && return edit!(obj, :channels; ch, name = value)
    return edit!(obj, :channels; ch, type = value)
end

"""
    rename_channel(obj; <keyword arguments>)

Deprecated, use `edit(obj, :channels; ch = ch, name = name)`.
"""
function rename_channel(obj::NA.NEURO; ch::String, name::String)::NA.NEURO
    _deprecated("rename_channel", "edit(obj, :channels; ch = ch, name = name)")
    return edit(obj, :channels; ch, name)
end

"""
    rename_channel!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :channels; ch = ch, name = name)`.
"""
function rename_channel!(obj::NA.NEURO; ch::String, name::String)::Nothing
    _deprecated("rename_channel!", "edit!(obj, :channels; ch = ch, name = name)")
    return edit!(obj, :channels; ch, name)
end

"""
    set_channel_type(obj; <keyword arguments>)

Deprecated, use `edit(obj, :channels; ch = ch, type = type)`.
"""
function set_channel_type(obj::NA.NEURO; ch::String, type::String)::NA.NEURO
    _deprecated("set_channel_type", "edit(obj, :channels; ch = ch, type = type)")
    ch = labels(obj)[_single_channel(obj, ch)]
    return edit(obj, :channels; ch, type)
end

"""
    set_channel_type!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :channels; ch = ch, type = type)`.
"""
function set_channel_type!(obj::NA.NEURO; ch::String, type::String)::Nothing
    _deprecated("set_channel_type!", "edit!(obj, :channels; ch = ch, type = type)")
    ch = labels(obj)[_single_channel(obj, ch)]
    return edit!(obj, :channels; ch, type)
end

"""
    edit_marker(obj; <keyword arguments>)

Deprecated, use `edit(obj, :markers; <keyword arguments>)`.
"""
function edit_marker(obj::NA.NEURO; kwargs...)::NA.NEURO
    _deprecated("edit_marker", "edit(obj, :markers; ...)")
    return edit(obj, :markers; kwargs...)
end

"""
    edit_marker!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :markers; <keyword arguments>)`.
"""
function edit_marker!(obj::NA.NEURO; kwargs...)::Nothing
    _deprecated("edit_marker!", "edit!(obj, :markers; ...)")
    return edit!(obj, :markers; kwargs...)
end

"""
    set_locs_coord(obj; <keyword arguments>)

Deprecated, use `edit(obj, :locs; system = system, unit = unit)`.
"""
function set_locs_coord(
    obj::NA.NEURO;
    system::Union{Nothing, String} = nothing,
    unit::Union{Nothing, String} = nothing,
)::NA.NEURO
    _deprecated("set_locs_coord", "edit(obj, :locs; system = system, unit = unit)")
    c = locs_coord(obj)
    return edit(
        obj, :locs; system = something(system, c.system), unit = something(unit, c.unit),
    )
end

"""
    set_locs_coord!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :locs; system = system, unit = unit)`.
"""
function set_locs_coord!(
    obj::NA.NEURO;
    system::Union{Nothing, String} = nothing,
    unit::Union{Nothing, String} = nothing,
)::Nothing
    _deprecated("set_locs_coord!", "edit!(obj, :locs; system = system, unit = unit)")
    c = locs_coord(obj)
    return edit!(
        obj, :locs; system = something(system, c.system), unit = something(unit, c.unit),
    )
end

# coordinates are edited with edit!(obj, :locs), the label and type with edit!(obj, :channels)
function _edit_locs_old!(obj::NA.NEURO; ch, name::String, type::String, kwargs...)::Nothing
    kw = (; (k => v for (k, v) in pairs(kwargs) if !isnothing(v))...)
    isnothing(ch) && throw(
        ArgumentError(
            "ch must be specified to edit coordinates, name or type of a channel.",
        ),
    )
    ch = labels(obj)[_single_channel(obj, ch)]
    isempty(kw) || edit!(obj, :locs; ch, kw...)
    type == "" || edit!(obj, :channels; ch, type)
    name == "" || edit!(obj, :channels; ch, name)
    return nothing
end

"""
    edit_locs(obj; <keyword arguments>)

Deprecated, use `edit(obj)` (interactive editor), `edit(obj, :locs; ...)` (coordinates) or `edit(obj, :channels; ...)` (name and type).
"""
function edit_locs(
    obj::NA.NEURO;
    ch::Union{String, Nothing} = nothing,
    name::String = "",
    type::String = "",
    kwargs...,
)::NA.NEURO
    gui = isnothing(ch) && isempty(kwargs) && name == "" && type == ""
    _deprecated("edit_locs", gui ? "edit(obj)" : "edit(obj, :locs; ...)")
    gui && return edit(obj)
    obj_new = deepcopy(obj)
    _edit_locs_old!(obj_new; ch, name, type, kwargs...)
    return obj_new
end

"""
    edit_locs!(obj; <keyword arguments>)

Deprecated, use `edit!(obj)` (interactive editor), `edit!(obj, :locs; ...)` (coordinates) or `edit!(obj, :channels; ...)` (name and type).
"""
function edit_locs!(
    obj::NA.NEURO;
    ch::Union{String, Nothing} = nothing,
    name::String = "",
    type::String = "",
    kwargs...,
)::Nothing
    gui = isnothing(ch) && isempty(kwargs) && name == "" && type == ""
    _deprecated("edit_locs!", gui ? "edit!(obj)" : "edit!(obj, :locs; ...)")
    gui && return edit!(obj)
    return _edit_locs_old!(obj; ch, name, type, kwargs...)
end

"""
    append_channel(args...; <keyword arguments>)

Deprecated, use `add_channel()` (the same arguments).
"""
function append_channel(args...; kwargs...)::NA.NEURO
    _deprecated("append_channel", "add_channel")
    return add_channel(args...; kwargs...)
end

"""
    insert_channel(obj; <keyword arguments>)

Deprecated, use `add_channel()` (the same arguments).
"""
function insert_channel(obj::NA.NEURO; pos::Int64, kwargs...)::NA.NEURO
    _deprecated("insert_channel", "add_channel")
    return add_channel(obj; pos, kwargs...)
end

"""
    replace_channel(obj; <keyword arguments>)

Deprecated, use `edit(obj, :channels; ch = ch, data = s)`.
"""
function replace_channel(obj::NA.NEURO; ch::String, s::AbstractArray)::NA.NEURO
    _deprecated("replace_channel", "edit(obj, :channels; ch = ch, data = s)")
    return edit(obj, :channels; ch = labels(obj)[_single_channel(obj, ch)], data = s)
end

"""
    append_channel!(args...; <keyword arguments>)

Deprecated, use `add_channel!()` (the same arguments).
"""
function append_channel!(args...; kwargs...)::Nothing
    _deprecated("append_channel!", "add_channel!")
    return add_channel!(args...; kwargs...)
end

"""
    insert_channel!(obj; <keyword arguments>)

Deprecated, use `add_channel!()` (the same arguments).
"""
function insert_channel!(obj::NA.NEURO; pos::Int64, kwargs...)::Nothing
    _deprecated("insert_channel!", "add_channel!")
    return add_channel!(obj; pos, kwargs...)
end

"""
    replace_channel!(obj; <keyword arguments>)

Deprecated, use `edit!(obj, :channels; ch = ch, data = s)`.
"""
function replace_channel!(obj::NA.NEURO; ch::String, s::AbstractArray)::Nothing
    _deprecated("replace_channel!", "edit!(obj, :channels; ch = ch, data = s)")
    return edit!(obj, :channels; ch = labels(obj)[_single_channel(obj, ch)], data = s)
end

"""
    add_markers(obj; <keyword arguments>)

Deprecated, use `add_marker(obj, markers; replace = true)` or, instead of `merge = true`, `add_marker(obj, markers)`.
"""
function add_markers(
    obj::NA.NEURO;
    markers::DataFrame,
    merge::Bool = false,
    dedup::Bool = merge,
    tol::Real = 0.5 / sr(obj),
)::NA.NEURO
    _deprecated(
        "add_markers",
        "add_marker(obj, markers" * (merge ? ")" : "; replace = true)"),
    )
    return add_marker(obj, markers; replace = !merge, dedup, tol)
end

"""
    delete_pair(obj; <keyword arguments>)

Deprecated, use `delete_channel(obj; pair = pair)`.
"""
function delete_pair(obj::NA.NEURO; pair::Union{String, Vector{String}})::NA.NEURO
    _deprecated("delete_pair", "delete_channel(obj; pair = pair)")
    return delete_channel(obj; pair)
end

"""
    add_markers!(obj; <keyword arguments>)

Deprecated, use `add_marker!(obj, markers; replace = true)` or, instead of `merge = true`, `add_marker!(obj, markers)`.
"""
function add_markers!(
    obj::NA.NEURO;
    markers::DataFrame,
    merge::Bool = false,
    dedup::Bool = merge,
    tol::Real = 0.5 / sr(obj),
)::Nothing
    _deprecated(
        "add_markers!",
        "add_marker!(obj, markers" * (merge ? ")" : "; replace = true)"),
    )
    return add_marker!(obj, markers; replace = !merge, dedup, tol)
end

"""
    delete_pair!(obj; <keyword arguments>)

Deprecated, use `delete_channel!(obj; pair = pair)`.
"""
function delete_pair!(obj::NA.NEURO; pair::Union{String, Vector{String}})::Nothing
    _deprecated("delete_pair!", "delete_channel!(obj; pair = pair)")
    return delete_channel!(obj; pair)
end

"""
    view_note(obj)

Deprecated, use `obj.header.notes` or `info(obj, :header)`.
"""
function view_note(obj::NA.NEURO)::String
    _warn("Function view_note() is deprecated, please use obj.header.notes instead.")
    return obj.header.notes
end

"""
    locs_details(obj; <keyword arguments>)

Deprecated, use `info(obj, :locs; ch = ch)`; to get the values: `info(obj, :locs; ch = ch, df = true)`.
"""
function locs_details(obj::NA.NEURO; ch::String, out::Bool = true)::NamedTuple
    _deprecated("locs_details", "info(obj, :locs; ch = ch)")
    length(get_channel(obj; ch = ch)) == 1 ||
        throw(ArgumentError("ch must resolve to exactly one channel."))
    out && info(obj, :locs; ch)
    l = info(obj, :locs; ch, df = true)[1, :]
    return (
        label = l.label,
        theta_pl = l.loc_theta,
        radius_pl = l.loc_radius,
        x = l.loc_x,
        y = l.loc_y,
        z = l.loc_z,
        theta_sph = l.loc_theta_sph,
        radius_sph = l.loc_radius_sph,
        phi_sph = l.loc_phi_sph,
    )
end

# importers of locations: import_locs() (the format by the extension)
for f in (
    :asc, :csd, :csv, :ced, :dat, :egi, :elc, :elp, :fiff, :geo, :locs, :mat, :sfp, :tsv,
    :txt,
)
    name = Symbol(:import_locs_, f)
    @eval begin
        export $name
        @doc """
            $($(string(name)))(file_name)

        Deprecated, use `import_locs()`.
        """ function $name(file_name::String; kwargs...)::DataFrame
            _deprecated($(string(name)), "import_locs")
            return $(Symbol(:_, name))(file_name; kwargs...)
        end
    end
end

# normalization methods: normalize(s, method)
for f in (
    :fisher, :gauss, :invroot, :log, :log10, :mad, :minmax, :n, :neg, :neglog, :neglog10,
    :perc, :pos, :rank, :sigmoid, :softmax, :zscore,
)
    name = Symbol(:normalize_, f)
    @eval begin
        export $name
        @doc """
            $($(string(name)))(s)

        Deprecated, use `normalize(s, :$($(string(f))))`.
        """ function $name(s::AbstractArray, args...; kwargs...)::AbstractArray
            _deprecated($(string(name)), $("normalize(s, :$f)"))
            return $(Symbol(:_, name))(s, args...; kwargs...)
        end
    end
end

# stationarity(s; method)
for f in (:hilbert, :mean, :var)
    name = Symbol(:stationarity_, f)
    @eval begin
        export $name
        @doc """
            $($(string(name)))(s)

        Deprecated, use `stationarity(s; method = :$($(string(f))))`.
        """ function $name(s::AbstractVector; kwargs...)::Vector{Float64}
            _deprecated($(string(name)), $("stationarity(s; method = :$f)"))
            return $(Symbol(:_, name))(s; kwargs...)
        end
    end
end

# psd(s; method)
for (name, f) in ((:ghpsd, :gh), (:mwpsd, :mw))
    @eval begin
        export $name
        @doc """
            $($(string(name)))(s; <keyword arguments>)

        Deprecated, use `psd(s; fs = fs, method = :$($(string(f))))`.
        """ function $name(s::AbstractVector; kwargs...)::NamedTuple
            _deprecated($(string(name)), $("psd(s; fs = fs, method = :$f)"))
            return $(Symbol(:_, name))(s; kwargs...)
        end
    end
end

# reference(obj; method), interpolate_channel(obj; method), denoise(obj; method) and
# smooth(obj; method)
for (f, names) in (
    ("reference", [Symbol(:reference_, m) => m for m in keys(_REFERENCE_ARGS)]),
    (
        "interpolate_channel",
        [Symbol(m, :interpolate_channel) => m for m in keys(_INTERPOLATE_ARGS)],
    ),
    ("denoise", [Symbol(:denoise_, m) => m for m in keys(_DENOISE_ARGS)]),
    ("smooth", [Symbol(:filter_, m) => m for m in keys(_SMOOTH_ARGS)]),
)
    for (name, m) in names, b in ("", "!")
        f_old, f_new = Symbol(name, b), Symbol(f, b)
        @eval begin
            export $f_old
            @doc """
                $($(string(f_old)))(obj; <keyword arguments>)

            Deprecated, use `$($(string(f_new)))(obj; method = :$($(string(m))))`.
            """ function $f_old(obj::NA.NEURO; kwargs...)
                _deprecated($(string(f_old)), $("$f_new(obj; method = :$m)"))
                # argument without any effect
                $(m in (:a, :m)) &&
                    (kwargs = (; (k => v for (k, v) in kwargs if k !== :med)...))
                return $f_new(obj; method = $(QuoteNode(m)), kwargs...)
            end
        end
    end
end

# envelope(obj; type, average)
for (name, type) in (tenv = :amp, penv = :pow, senv = :spec, henv = :hilbert) |> pairs,
    average in (nothing, :mean, :median)

    f_old = isnothing(average) ? name : Symbol(name, :_, average)
    f_new =
        "envelope(obj; type = :$type" *
        (isnothing(average) ? ")" : ", average = :$average)")
    @eval begin
        export $f_old
        @doc """
            $($(string(f_old)))(obj; <keyword arguments>)

        Deprecated, use `$($f_new)`.
        """ function $f_old(obj::NA.NEURO; kwargs...)
            _deprecated($(string(f_old)), $f_new)
            return envelope(
                obj; type = $(QuoteNode(type)), average = $(QuoteNode(average)), kwargs...,
            )
        end
    end
end

# edit(locs, method)
for (f_old, method, args) in (
        [
            (Symbol("locs_$(from)2$to"), :convert, (; from, to)) for
            from in (:cart, :sph, :pol) for to in (:cart, :sph, :pol) if from !== to
        ]...,
        [(Symbol(:locs_flip, axis), :flip, (; axis)) for axis in (:x, :y, :z)]...,
        [(Symbol(:locs_rot, axis), :rotate, (; axis)) for axis in (:x, :y, :z)]...,
        [
            (Symbol(:locs_, method), method, (;)) for method in
            (:flip, :rotate, :swapxy, :scale, :normalize, :center, :convert, :generate)
        ]...,
        (:locs_origin, :shift, (;)),
    ),
    b in ("", "!")

    f_old, f_new = Symbol(f_old, b), Symbol(:edit, b)
    s =
        "$f_new(locs, :$method" * (isempty(args) ? "" : "; ") *
        join(["$k = :$v" for (k, v) in pairs(args)], ", ") * ")"
    @eval begin
        export $f_old
        @doc """
            $($(string(f_old)))(locs; <keyword arguments>)

        Deprecated, use `$($s)`.
        """ function $f_old(locs::DataFrame; kwargs...)
            _deprecated($(string(f_old)), $s)
            return $f_new(locs, $(QuoteNode(method)); $args..., kwargs...)
        end
    end
end

# edit(obj, :locs, method)
for (f_old, f_new, method) in (
    (:locs_generate, :edit, :generate),
    (:locs_generate!, :edit!, :generate),
    (:locs_origin!, :edit!, :shift),
)
    @eval function $f_old(obj::NA.NEURO; kwargs...)
        _deprecated($(string(f_old)), $("$f_new(obj, :locs, :$method)"))
        return $f_new(obj, :locs, $(QuoteNode(method)); kwargs...)
    end
end

# plot(obj), plot(mri), plot(study, :psd), etc.
for (f_old, s) in (
    (:plot_cont, "plot(obj)"),
    (:plot_ep, "plot(obj)"),
    (:plot_slices, "plot(mri)"),
    (:plot_volume, "plot(mri; type = :volume)"),
    (:plot_surface, "plot(srf)"),
    (:plot_dipole, "plot(dipole)"),
    (:plot_stc, "plot(stc, srf)"),
    [
        (Symbol(:plot_study_, k), "plot(study, :$k)") for
        k in (:avg, :psd, :tf, :itpc, :erds, :avg_measures)
    ]...,
    [
        (Symbol(:plot_study_, k), "plot(study, :$k, kind)") for
        k in (:topo, :values, :covariate)
    ]...,
)
    @eval begin
        export $f_old
        @doc """
            $($(string(f_old)))(args...; <keyword arguments>)

        Deprecated, use `$($s)` (the same arguments).
        """ function $f_old(args...; kwargs...)
            _deprecated($(string(f_old)), $s)
            return $(Symbol(:_, f_old))(args...; kwargs...)
        end
    end
end

# plot_avg(t, s) and plot_study_overview(ov) plot values and are not deprecated
function plot_avg(obj::Union{NA.NEURO, Vector{NA.NEURO}}; kwargs...)
    _deprecated("plot_avg(obj)", "plot(obj)")
    return _plot_avg(obj; kwargs...)
end
function plot_study_overview(study::NA.STUDY; kwargs...)
    _deprecated("plot_study_overview(study)", "plot(study, :overview)")
    return _plot_study_overview(study; kwargs...)
end

# plot(obj, :locs), etc.; plot_locs(locs), plot_topo(s), etc. plot values and are not deprecated
for k in _OBJ_PLOTS
    f_old = Symbol(:plot_, k)
    @eval function $f_old(obj::NA.NEURO; kwargs...)
        _deprecated($("$f_old(obj)"), $("plot(obj, :$k)"))
        return $(Symbol(:_plot_element_, k))(obj; kwargs...)
    end
end

# set_prefs(; verbose = true), etc.
for k in keys(_SCOPED_PREFS)
    f_old = Symbol(:set_, k)
    s = "set_prefs(; $k = value)"
    @eval begin
        export $f_old
        @doc """
            $($(string(f_old)))(value)

        Deprecated, use `$($s)`.
        """ function $f_old(value::Bool)::Nothing
            _deprecated($(string(f_old)), $s)
            return set_prefs(; $k = value)
        end
    end
end

export vch

"""
    vch(obj; f)

Deprecated, use `add_channel(obj, "label" => f)`.
"""
function vch(obj::NA.NEURO; f::String)::Array{Float64, 3}
    _deprecated("vch", "add_channel(obj, \"label\" => f)")
    s = zeros(1, epoch_len(obj), nepochs(obj))
    f_func, idx = _formula_parse(labels(obj), f)
    _formula_eval!(
        @view(s[1, :, :]), f_func, (k, ep) -> @view(obj.data[idx[k], :, ep]), length(idx),
    )
    return s
end

export cluster_perm

"""
    cluster_perm(xs...; <keyword arguments>)

Deprecated, use `mass_perm(xs...; method = :cluster)`. The p-values of the clusters of the points are in `p_adj` (previously `p_cluster`).
"""
function cluster_perm(xs::AbstractArray{<:Real}...; kwargs...)::NamedTuple
    _deprecated("cluster_perm", "mass_perm(xs...; method = :cluster)")
    r = mass_perm(xs...; method = :cluster, kwargs...)
    return merge(r, (; p_cluster = r.p_adj))
end

# ------------------------------------------------------------------------------
# plots of the measures of an object: the result of the analysis function is plotted by plot()

# signal of the old arguments `seg` (continuous objects) and `ep` (epoched objects)
function _old_plot_signal(obj::NA.NEURO; seg::Tuple{Real, Real}, ep::Int64)::NA.NEURO
    if nepochs(obj) == 1
        ep == 0 || throw(ArgumentError("For continuous object, ep must not be specified."))
        seg == (0, 10) && obj.time_pts[end] < 10 && return obj
        _check_segment(obj, seg)
        return _silent(() -> crop(obj; seg = seg))
    end
    ep != 0 || throw(ArgumentError("For epoched object, ep must be specified."))
    _check_epochs(obj, ep)
    return _silent(() -> keep_epoch(obj; ep = ep))
end

export plot_acf

# keyword arguments of the plot and of the analysis function
_split_kwargs(k::Tuple, kwargs) =
    (
        (; (p for p in kwargs if first(p) in k)...),
        (; (p for p in kwargs if !(first(p) in k))...),
    )

"""
    plot_psd(obj; <keyword arguments>)

Deprecated, use `plot(psd(obj; ch); <keyword arguments>)`.
"""
function plot_psd(
    obj::NA.NEURO;
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    ch::Union{String, Vector{String}, Regex} = _modality(obj),
    db::Bool = true,
    ref::Symbol = :abs,
    kwargs...,
)
    f = ref === :abs ? psd : psd_rel
    _deprecated("plot_psd(obj)", "plot($f(obj; ch))")
    o = _old_plot_signal(obj; seg = seg, ep = ep)
    k = (:method, :nt, :wlen, :woverlap, :w, :ncyc, :gw, :demean)
    k1, k2 = _split_kwargs(k, kwargs)
    r = if ref === :abs
        psd(o; ch, exclude_bad_channels = false, k1...)
    else
        flim = ref === :total ? nothing : band_frq(obj; band = ref)
        psd_rel(o; ch, flim, db, exclude_bad_channels = false, k1...)
    end
    return plot(r; db, k2...)
end

"""
    plot_phs(obj; <keyword arguments>)

Deprecated, use `plot(phs(obj; ch); <keyword arguments>)`.
"""
function plot_phs(
    obj::NA.NEURO;
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    ch::Union{String, Vector{String}, Regex} = "all",
    kwargs...,
)
    _deprecated("plot_phs(obj)", "plot(phs(obj; ch))")
    o = _old_plot_signal(obj; seg = seg, ep = ep)
    return plot(phs(o; ch, exclude_bad_channels = false); kwargs...)
end

"""
    plot_spectrogram(obj; <keyword arguments>)

Deprecated, use `plot(spectrogram(obj; ch); <keyword arguments>)`.
"""
function plot_spectrogram(
    obj::NA.NEURO;
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    ch::Union{String, Vector{String}, Regex} = _modality(obj),
    kwargs...,
)
    _deprecated("plot_spectrogram(obj)", "plot(spectrogram(obj; ch))")
    o = _old_plot_signal(obj; seg = seg, ep = ep)
    k = (:method, :nt, :fsmo, :wlen, :woverlap, :w, :gw, :wt, :ncyc)
    k1, k2 = _split_kwargs(k, kwargs)
    return plot(spectrogram(o; ch, db = false, exclude_bad_channels = false, k1...); k2...)
end

"""
    plot_coherence(obj; <keyword arguments>)

Deprecated, use `plot(coherence(obj, obj; ch1, ch2); <keyword arguments>)` (`value` instead of `type`).
"""
function plot_coherence(
    obj::NA.NEURO;
    ch1::Union{String, Vector{String}, Regex},
    ch2::Union{String, Vector{String}, Regex},
    type::Symbol = :msc,
    kwargs...,
)
    _deprecated("plot_coherence(obj)", "plot(coherence(obj, obj; ch1, ch2))")
    k = (:frq, :xlabel, :ylabel, :title, :avg, :ci95, :leg, :mono, :gui)
    k1, k2 = _split_kwargs(k, kwargs)
    return plot(coherence(obj, obj; ch1, ch2, k2...); value = type, k1...)
end

"""
    plot_granger(obj; <keyword arguments>)

Deprecated, use `plot(granger(obj; ch); <keyword arguments>)` or `plot(granger_spectral(obj; ch); <keyword arguments>)`.
"""
function plot_granger(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    spectral::Bool = false,
    kwargs...,
)
    f = spectral ? granger_spectral : granger
    _deprecated("plot_granger(obj)", "plot($f(obj; ch))")
    k = (:alpha, :sig, :values, :flim, :title, :cb_title, :cmap, :mono, :gui)
    k1, k2 = _split_kwargs(k, kwargs)
    return plot(f(obj; ch, k2...); k1...)
end

"""
    plot_acf(obj; <keyword arguments>)

Deprecated, use `plot(acor(obj; ch); markers = [:acw50, :acw0], <keyword arguments>)`.
"""
function plot_acf(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol} = nothing,
    l::Real = 1.0,
    markers::Vector{Symbol} = [:acw50, :acw0],
    method::Symbol = :sum,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    kwargs...,
)
    _deprecated("plot_acf(obj)", "plot(acor(obj; ch); markers = [:acw50, :acw0])")
    l > 0 || throw(ArgumentError("l must be > 0."))
    n = min(round(Int64, l * sr(obj)), epoch_len(obj) - 1)
    r = acor(obj; ch, l = n, method, exclude_bad_channels)
    return plot(r; ep = _ep(obj, ep), markers, kwargs...)
end

"""
    plot_xac(obj; <keyword arguments>)

Deprecated, use `plot(acor(obj; ch))`, `plot(acov(obj; ch))`, `plot(xcor(obj, obj; ch1, ch2))` or `plot(xcov(obj, obj; ch1, ch2))`.
"""
function plot_xac(
    obj::NA.NEURO;
    ch1::String,
    ch2::Union{Nothing, String} = nothing,
    type::Symbol = :cor,
    ep::Int64 = 1,
    kwargs...,
)
    _check_var(type, [:cor, :cov], "type")
    k1, k2 = _split_kwargs((:xlabel, :ylabel, :title, :gui), kwargs)
    if isnothing(ch2)
        f = type === :cor ? acor : acov
        _deprecated("plot_xac(obj)", "plot($f(obj; ch))")
        return plot(f(obj; ch = ch1, k2...); ep, negative = true, k1...)
    end
    f = type === :cor ? xcor : xcov
    _deprecated("plot_xac(obj)", "plot($f(obj, obj; ch1, ch2))")
    return plot(f(obj, obj; ch1, ch2, ep1 = ep, ep2 = ep, k2...); k1...)
end

"""
    plot_erds(obj; <keyword arguments>)

Deprecated, use `plot(erds(obj; ch, bl, flim); <keyword arguments>)` or, instead of `type = :tf`, `plot(erds_tf(obj; ch, bl, flim); <keyword arguments>)`.
"""
function plot_erds(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    bl::Tuple{Real, Real},
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    type::Symbol = :normal,
    kwargs...,
)
    _check_var(type, [:normal, :tf, :topo], "type")
    f = type === :tf ? erds_tf : erds
    _deprecated("plot_erds(obj)", "plot($f(obj; ch, bl, flim))")
    type !== :tf && isnothing(flim) &&
        throw(ArgumentError("flim (frequency band) must be specified for type = :$type."))
    k = (
        :frq, :avg, :leg, :windows, :width, :lim, :crange, :xlabel, :ylabel, :title,
        :cmap,
        :mono, :gui,
    )
    k1, k2 = _split_kwargs(k, kwargs)
    r = f(obj; ch, bl, flim, k2...)
    return type === :tf ? plot(r; k1...) : plot(r; type, k1...)
end

"""
    plot_itpc(obj; <keyword arguments>)

Deprecated, use `plot(itpc(obj; ch, t))` or `plot(itpc_spec(obj; ch))`, with `f` (time course at a frequency) or `type = :topo` (channels at their locations).
"""
function plot_itpc(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    type::Symbol = :polar,
    t::Union{Nothing, Real} = nothing,
    f::Union{Nothing, Real} = nothing,
    flim::Tuple{Real, Real} = (0, sr(obj) / 2),
    nfrq::Int64 = _tlength(flim),
    frq::Symbol = :lin,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = (3, 10),
    w::Union{Vector{<:Real}, Nothing} = nothing,
    z::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    kwargs...,
)
    _check_var(type, [:polar, :spec, :frq, :topo], "type")
    value = z ? :itpcz : :itpc
    if type === :polar
        _deprecated("plot_itpc(obj)", "plot(itpc(obj; ch, t))")
        isnothing(t) && throw(ArgumentError("For type = :polar t must be specified."))
        return plot(
            itpc(obj; ch, t, w, exclude_bad_channels);
            value, (k => v for (k, v) in kwargs if k in (:title, :gui))...,
        )
    end
    _deprecated("plot_itpc(obj)", "plot(itpc_spec(obj; ch))")
    type === :frq && isnothing(f) &&
        throw(ArgumentError("For type = :frq f must be specified."))
    tp = type === :topo ? :topo : :normal
    if isnothing(f) || type === :spec
        r = itpc_spec(obj; ch, flim, nfrq, frq, ncyc, w, exclude_bad_channels)
        return plot(r; type = tp, value, kwargs...)
    end
    0 < f < sr(obj) / 2 || throw(ArgumentError("f must be in (0, $(sr(obj) / 2)) Hz."))
    # only the frequency f, with its number of cycles in the map
    nc = _itpc_ncyc(f, ncyc; flim = flim, frq = frq)
    r = itpc_spec(
        obj;
        ch, flim = (f, (f + sr(obj) / 2) / 2), nfrq = 2, ncyc = nc, w,
        exclude_bad_channels,
    )
    return plot(r; type = tp, value, f, kwargs...)
end

for (f_old, f_new) in ((:plot_eros, :eros), (:plot_erop, :erop))
    k = (
        :flim, :frq, :tm, :xlabel, :ylabel, :title, :cb, :cmap, :mono, :smooth, :ks, :gui,
    )
    @eval begin
        @doc """
            $($(string(f_old)))(obj; <keyword arguments>)

        Deprecated, use `plot($($(string(f_new)))(obj; ch); <keyword arguments>)`.
        """ function $f_old(obj::NA.NEURO; ch::String, db::Bool = true, kwargs...)
            _deprecated($("$f_old(obj)"), $("plot($f_new(obj; ch))"))
            k1, k2 = _split_kwargs($k, kwargs)
            return plot($f_new(obj; ch, db, k2...); db, k1...)
        end
    end
end

"""
    plot_pac(obj; <keyword arguments>)

Deprecated, use `plot(pac(obj; ch, flo, fhi))` or, for the phase of `ch` and the amplitude of `ch2`, `plot(pac(obj, obj; ch1 = ch, ch2, flo, fhi))`.
"""
function plot_pac(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ch2::Union{Nothing, String, Vector{String}, Regex} = nothing,
    ep::Union{Int64, AbstractVector{<:Integer}, Symbol} = :all,
    kwargs...,
)
    _deprecated("plot_pac(obj)", "plot(pac(obj; ch, flo, fhi))")
    k1, k2 = _split_kwargs((:title, :mono, :gui), kwargs)
    r = pac(obj, obj; ch1 = ch, ch2 = something(ch2, ch), ep1 = ep, ep2 = ep, k2...)
    return plot(r; type = :phase, k1...)
end
