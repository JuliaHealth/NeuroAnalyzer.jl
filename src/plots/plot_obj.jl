# ------------------------------------------------------------------------------
# object-level plots (`plot_*(obj; ...)`): select the channels and the data of a NEURO object,
# calculate the measure, set the default labels and pass the values to the plot of the measure
# (`plot_*(values; ...)`), which draws them with the general plot types (plot_types.jl)

# channels of an object-level plot (indices), at least `min_n`
function _plot_obj_ch(
    obj::NA.NEURO,
    ch::Union{String, Vector{String}, Regex};
    exclude_bad_channels::Bool = false,
    min_n::Int64 = 1,
)::Vector{Int64}
    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) >= min_n ||
        throw(ArgumentError("At least $min_n channels must be selected."))
    return ch
end

"""
    _plot_obj_signal(obj, ch; seg, ep)

Signal of an object-level plot: of a continuous object the time segment `seg` (the default `(0, 10)` is shortened to the signal length), of an epoched object the epoch `ep`.

# Returns

Named tuple:

- `signal`: view of the signal, channels `ch` (a vector for a single channel index)
- `t::Vector{Float64}`: time points
- `suffix::String`: title suffix: the epoch or the time window
"""
function _plot_obj_signal(
    obj::NA.NEURO,
    ch::Union{Int64, AbstractVector{Int64}};
    seg::Tuple{Real, Real},
    ep::Int64,
)
    if nepochs(obj) == 1
        ep == 0 || throw(ArgumentError("For continuous object, ep must not be specified."))
        if obj.time_pts[end] < 10 && seg == (0, 10)
            seg = (0, obj.time_pts[end])
        else
            _check_segment(obj, seg)
        end
        s1, s2 = vsearch(seg[1], obj.time_pts), vsearch(seg[2], obj.time_pts)
        t = obj.time_pts[s1:s2]
        _, t_s1, _, t_s2 = _convert_t(t[1], t[end])
        return (
            signal = @view(obj.data[ch, s1:s2, 1]),
            t = t,
            suffix = "\n[time window: $t_s1:$t_s2]",
        )
    end
    ep != 0 || throw(ArgumentError("For epoched object, ep must be specified."))
    _check_epochs(obj, ep)
    return (
        signal = @view(obj.data[ch, :, ep]),
        t = obj.epoch_time,
        suffix = "\n[epoch: $ep]",
    )
end

"""
    _plot_obj_locs(obj, ch)

Locations of the channels `ch` of a topographical object-level plot (`type = :topo`), in the order of the channels (the rows of the data); MEG sensors are placed as in the helmet. The channels must have locations and be of one type.

# Returns

- `DataFrame`: one row per channel
"""
function _plot_obj_locs(
    obj::NA.NEURO,
    ch::Union{Int64, AbstractVector{Int64}},
)::DataFrame
    _has_locs(obj)
    _check_ch_locs(ch, labels(obj), obj.locs[!, :label])
    ch = [ch;]
    return _plot_ch_locs(
        obj.locs, labels(obj)[ch], obj.header.recording[:channel_type][ch];
        dev_head = _dev_head(obj),
    )
end

# the same for the channel labels and types (`locs`: channel locations of the object)
function _plot_ch_locs(
    locs::DataFrame,
    clabels::Vector{String},
    types::AbstractVector{String};
    dev_head::Union{Nothing, Matrix{Float64}} = nothing,
)::DataFrame
    DataFrames.nrow(locs) > 0 || throw(ArgumentError("Channel locations not available."))
    _check_ch_locs(collect(eachindex(clabels)), clabels, locs[!, :label])
    length(unique(types)) == 1 || throw(
        ArgumentError("For multi-channel topo plot all channels must be of the same type."),
    )
    locs = _locs_unit(locs)[_find_bylabel(locs, clabels), :]
    # MEG: sensors of the helmet around the head (azimuthal projection)
    any(in(("mag", "grad")), types) &&
        (locs = _locs_helmet(locs; dev_head = dev_head))
    return locs
end

# a single channel of an object-level plot: index and label
function _plot_obj_ch1(
    obj::NA.NEURO,
    ch::Union{String, Vector{String}, Regex};
    exclude_bad_channels::Bool = false,
    name::String = "ch",
)::Tuple{Int64, String}
    chi = _get_ch(obj, ch, exclude_bad_channels)
    isempty(chi) && throw(ArgumentError("No channels selected ($name)."))
    length(chi) == 1 || throw(ArgumentError("$name must specify a single channel."))
    return (chi[1], labels(obj)[chi[1]])
end

# epoch of an object-level plot (a continuous object has one epoch)
function _plot_obj_ep(obj::NA.NEURO, ep::Int64)::Int64
    _check_epochs(obj, ep)
    return ep
end

# value of a label or title argument: `d` if it is "default"
_plot_obj_dflt(v::String, d::String)::String = v == "default" ? d : v

# ICA decomposition of an object-level plot: the given `ic` and `ic_mw`, or calculated with
# `ica_decompose()` (`kwargs` are passed to it); `computed` is `true` if it was calculated
function _plot_obj_ica(
    obj::NA.NEURO,
    ch::Union{String, Vector{String}, Regex},
    ic::Union{Nothing, Matrix{Float64}, Array{Float64, 3}},
    ic_mw::Union{Nothing, Matrix{Float64}},
    ic_var::Union{Nothing, Vector{Float64}};
    kwargs...,
)
    isnothing(ic) == isnothing(ic_mw) ||
        throw(ArgumentError("ic and ic_mw must be given together."))
    if isnothing(ic)
        r = ica_decompose(obj; ch = ch, kwargs...)
        return (r.ic, r.ic_mw, r.ic_var, true)
    end
    isempty(kwargs) ||
        throw(
            ArgumentError(
                "Keyword arguments $(join(keys(kwargs), ", ")) are used only when ic and ic_mw are not given.",
            ),
        )
    return (ic, ic_mw, ic_var, false)
end
