export plot_study_stats
export plot_study_clusters
export plot_study_overview

# plots of a STUDY: one documented method of plot() for each kind of plot
const _STUDY_PLOTS = [
    :overview, :avg, :psd, :topo, :tf, :itpc, :erds, :values, :covariate, :avg_measures,
]

"""
    plot(study, type; <keyword arguments>)
    plot(study, type, kind; <keyword arguments>)

Plot the recordings or the measures of a study (`study_measure!()`).

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `type::Symbol=:overview`: plot; its keyword arguments are described in its own docstring:
    - `:overview`: recordings, numbers of epochs and bad channels
    - `:avg`: grand averages (ERP, ERF)
    - `:psd`: power spectra
    - `:topo`: topographical maps in time windows (`kind = :avg`, default) or frequency bands (`kind = :psd`)
    - `:tf`: time-frequency power
    - `:itpc`: inter-trial phase clustering
    - `:erds`: event-related desynchronization and synchronization
    - `:values`: values of the subjects, by the levels of a factor
    - `:covariate`: values of the subjects against a covariate
    - `:avg_measures`: measurement window and measured points on the averages of the subjects
- `kind::Symbol`: measure; for `:topo`, `:values` and `:covariate` only

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure

# See also

`plot_study_stats()`, `plot_study_clusters()`, `study_measure!()`

# Examples

```julia
plot(study)
plot(study, :avg; ch = "Pz")
plot(study, :topo, :psd)
plot(study, :values, :avg; ch = "Pz", tlim = (0.3, 0.5))
```
"""
function plot(
    study::NA.STUDY,
    type::Symbol = :overview,
    kind::Union{Nothing, Symbol} = nothing;
    kwargs...,
)::Union{Nothing, GLMakie.Figure}
    _check_var(type, _STUDY_PLOTS, "type")
    if isnothing(kind)
        type in (:values, :covariate) &&
            throw(ArgumentError("A measure must be given, e.g. plot(study, :$type, :avg)."))
        return plot(study, Val(type); kwargs...)
    end
    type in (:topo, :values, :covariate) ||
        throw(ArgumentError("plot(study, :$type) has no argument kind (:$kind)."))
    return plot(study, Val(type), kind; kwargs...)
end

"""
    plot(study, :avg; <keyword arguments>)

Plot group ERPs (ERFs for MEG) of a study: the grand average of each level of a factor (e.g. each group or condition) with its standard error or 95% confidence interval across subjects. Optionally the ERPs of the subjects are drawn behind the grand averages (butterfly), the difference wave of two levels is added and significant time ranges (from `study_stats()`) are drawn as bars below the waveforms. Requires the `:avg` measure (see `study_measure!()`).

The recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once. With several channels, the ERP of each subject is the mean of the channels (region of interest); bad channels of a subject (`NaN`) are left out of its mean.

With `type = :topo` the same plot is drawn for each channel at its location on the head; in the interactive window a left click on a small plot opens it enlarged.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged as a region of interest; `type = :topo`: the plotted channels; `"all"`: all channels of the measure
- `type::Symbol=:normal`: plot type:
    - `:normal`: one plot of the channel or of the region of interest
    - `:topo`: small plots of all selected channels at their locations
- `factor::Symbol=:condition`: factor whose levels are plotted: `:condition` or `:session` (within subjects), or a design column, e.g. `:group` (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels; at most 12. With `type = :topo` the legend has at most 4 rows and 3 columns; names too long for it are replaced by `cond. 1`, `cond. 2`, etc. and listed in a message
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `band::Symbol=:ci95`: band around the grand averages: `:ci95` (95% confidence interval across subjects, t distribution), `:se` (± standard error), `:sd` (± standard deviation, the spread of the subjects) or `:none`
- `subjects::Bool=false`: if `true`, draw the ERPs of the subjects behind the grand averages (thin lines in the colors of their levels)
- `diff::Bool=false`: if `true`, add the difference wave of the two plotted levels (first − second, dashed black line, with its band): for within-subject factors the mean of the differences of the subjects with data of both levels, for between-subject factors the difference of the grand averages (band: Welch standard error; no band for `band = :sd`)
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the `:avg` measure; its significant time points (`mask`) at the plotted channel(s) (with several channels: at any of them) are drawn as bars below the waveforms
- `ylim::Union{Symbol, Tuple{Real, Real}}=:common`: y-axis of the small plots (`type = :topo`): `:common` (the same for all channels), `:channel` (each channel scaled separately) or the given limits
- `locs::Union{Nothing, DataFrame}=nothing`: channel locations (`type = :topo`); `nothing`: the locations of the first recording
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `yrev::Bool=false`: if `true`, reverse the y-axis (negative up)
- `zl::Bool=true`: if `true`, draw a vertical line at t = 0
- `leg::Bool=true`: if `true`, draw a legend (outside the plot, on the right; `type = :topo`: in the upper right corner)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: level, time and amplitude under the mouse cursor; the figure is returned, except for `type = :topo` (the window is kept open)

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` for `type = :topo` with `gui = true` (the figure is shown in the interactive window)

# See also

`study_measure!()`, `study_stats()`, `study_avg()`, `plot(study, :topo)`

# Examples

```julia
st = study_stats(study, :avg; factor = :condition)
plot(study, :avg; ch = "Pz", factor = :condition, diff = true, stats = st)
# all channels at their locations
plot(study, :avg; ch = "all", type = :topo, stats = st, gui = false)
```
"""
function plot(study::NA.STUDY, ::Val{:avg}; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_study_avg(study; kwargs...)
end

function _plot_study_avg(
    study::NA.STUDY;
    ch::Union{String, Vector{String}},
    type::Symbol = :normal,
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    band::Symbol = :ci95,
    subjects::Bool = false,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    ylim::Union{Symbol, Tuple{Real, Real}} = :common,
    locs::Union{Nothing, DataFrame} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    yrev::Bool = false,
    zl::Bool = true,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(type, [:normal, :topo], "type")
    _check_var(band, [:ci95, :se, :sd, :none], "band")
    m = _study_measure(study, :avg)
    d, idx = _study_measure_rows(study, m)
    chs = ch == "all" && !("all" in m.labels) ? copy(m.labels) : vcat(ch)
    isempty(chs) && throw(ArgumentError("No channels selected."))
    chi = indexin(chs, m.labels)
    any(isnothing, chi) && throw(
        ArgumentError(
            "Channels not in measure :avg: $(join(chs[isnothing.(chi)], ", ")).",
        ),
    )
    chi = Int64.(chi)
    length(unique(m.unit[chi])) == 1 ||
        throw(ArgumentError("All channels must have the same unit."))

    # levels of the factor: subject ERPs (subject × channel × time) and subject IDs
    lv, A, ids = _study_level_data(m, d, idx; factor, levels, condition, group)
    length(lv) >= 1 || throw(ArgumentError("No levels to plot."))
    _check_groups(length(lv), "levels")
    diff && length(lv) != 2 &&
        throw(ArgumentError("diff requires 2 levels (levels: $(join(lv, ", ")))."))

    t = m.t
    unit = m.unit[chi[1]]
    within = factor in (:condition, :session)

    # significant time points of the plotted channels
    sig = nothing
    if !isnothing(stats)
        (haskey(stats, :kind) && stats.kind === :avg && haskey(stats, :mask)) ||
            throw(ArgumentError("stats must be a result of study_stats() for :avg."))
        stats = _study_stats_grid(stats, m)
        si = indexin(chs, stats.labels)
        any(isnothing, si) && throw(
            ArgumentError("Channels not in stats: $(join(chs[isnothing.(si)], ", "))."),
        )
        sig = stats.mask[Int64.(si), :]
        any(sig) || _info("No significant time points at the plotted channel(s).")
    end

    fl = factor === :condition ? "condition" : string(factor)
    band_str =
        band === :none ? "" :
        band === :ci95 ? " (95% CI)" : band === :sd ? " (± SD)" : " (± SE)"
    gd_label = diff ? "$(lv[1]) − $(lv[2])" : ""

    # small plots at the channel locations
    if type === :topo
        xl, yl, tt = _set_defaults(
            xlabel, ylabel, title,
            "Time [s]", "Amplitude [$unit]", "Grand average ERP by $fl" * band_str,
        )
        D = [_level_avgs(A, ids, [c]) for c in chi]
        return _plot_group_topo(
            _study_grid_locs(study, d, chs, locs),
            t,
            [[_ga_band(s, band) for s in S] for (S, _) in D];
            labels = string.(lv),
            short = factor === :condition ? "cond." :
                    factor in (:group, :session) ? string(factor) : "level",
            band = band !== :none,
            subjects = subjects ? first.(D) : nothing,
            gd = diff ?
                 [_level_diff(S, subj, within, band; strict = false) for (S, subj) in D] :
                 nothing,
            gd_label = gd_label,
            sig = sig,
            full = i -> _plot_study_avg(
                study;
                ch = chs[i], factor, levels, condition, group, band, subjects, diff,
                stats,
                xlabel, ylabel, yrev, zl, leg, mono,
            ),
            ylim = ylim,
            xlabel = xl,
            ylabel = yl,
            title = tt,
            yrev = yrev,
            zl = zl,
            leg = leg,
            mono = mono,
            gui = gui,
            wtitle = "plot(): study, avg",
        )
    end

    # mean of the channels: grand averages and their bands
    S, subj = _level_avgs(A, ids, chi)
    ga = [_ga_band(s, band) for s in S]
    gd = diff ? _level_diff(S, subj, within, band) : nothing

    # prepare plot
    GLMakie.activate!(; title = "plot(): study, avg")
    fig = GLMakie.Figure(; size = (900, 450))
    ch_str = length(chs) == 1 ? chs[1] : "mean of $(length(chs)) channels"
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title,
        "Time [s]", "Amplitude [$unit]",
        "Grand average ERP, $ch_str, by $fl" * band_str,
    )
    ax = _lines_axis(
        fig;
        xlabel = xl,
        ylabel = yl,
        title = tt,
        xaxis = :time,
        xscale = :lin,
        yreversed = yrev,
    )
    zl && GLMakie.vlines!(ax, 0; color = :gray, linestyle = :dash, linewidth = 2)
    GLMakie.hlines!(ax, 0; color = :gray, linewidth = 0.5)

    # grand averages of the levels (y range of everything drawn: room for the significance
    # bars below the waveforms)
    ys = _group_lines!(
        ax, t, ga;
        labels = lv,
        colors = _group_colors(length(lv); mono = mono),
        band = band !== :none,
        subjects = subjects ? S : nothing,
        gd = gd,
        gd_label = gd_label,
    )
    y1, y2 = isempty(ys) ? (-1.0, 1.0) : extrema(ys)
    y1 == y2 && (y1 -= 1; y2 += 1)
    pad = 0.05 * (y2 - y1)
    y_lo = y1 - pad
    if !isnothing(sig)
        # bars at the bottom of the plot (the top if the y-axis is reversed: below the
        # waveforms on the screen)
        y_lo = y1 - 0.13 * (y2 - y1)
        _sig_bars!(
            ax, t, vec(any(sig; dims = 1)), y1 - 0.08 * (y2 - y1); mono = mono,
        )
    end
    GLMakie.ylims!(ax, yrev ? (y2 + pad, y_lo) : (y_lo, y2 + pad))

    leg && _side_legend!(fig, ax)

    gui && _hover_readout!(ax; xunits = "s")

    return fig
end

"""
    plot(study, :psd; <keyword arguments>)

Plot group power spectra of a study: the mean spectrum of each level of a factor (e.g. each group or condition) with its standard error or 95% confidence interval across subjects. Optionally the spectra of the subjects are drawn behind the means, the difference of two levels is added and significant frequencies (from `study_stats()`) are shaded. Requires the `:psd` measure (see `study_measure!()`); band-power topographical maps: `plot(study, :topo, :psd)`.

The recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once. The power of each subject is converted to dB before averaging (`db = true`). With several channels, the spectrum of each subject is the mean of the channels (region of interest); bad channels of a subject (`NaN`) are left out of its mean.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged as a region of interest
- `factor::Symbol=:condition`: factor whose levels are plotted: `:condition` or `:session` (within subjects), or a design column, e.g. `:group` (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels; at most 12
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `db::Bool=true`: average the power of the subjects in dB
- `band::Symbol=:se`: band around the means: `:se` (± standard error), `:ci95` (95% confidence interval across subjects, t distribution), `:sd` (± standard deviation, the spread of the subjects) or `:none`
- `subjects::Bool=false`: if `true`, draw the spectra of the subjects behind the means (thin lines in the colors of their levels)
- `diff::Bool=false`: if `true`, add the difference of the two plotted levels (first − second, dashed black line, with its band): for within-subject factors the mean of the differences of the subjects with data of both levels, for between-subject factors the difference of the means (band: Welch standard error; no band for `band = :sd`)
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the `:psd` measure; its significant frequencies (`mask`) at the plotted channel(s) (with several channels: at any of them) are shaded
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits; `nothing`: all frequencies
- `frq::Symbol=:lin`: frequency scaling: `:lin` (linear) or `:log` (logarithmic; 0 Hz is left out)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `leg::Bool=true`: if `true`, draw a legend (outside the plot, on the right)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: level, frequency and power under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_measure!()`, `study_stats()`, `plot(study, :topo)`
"""
function plot(study::NA.STUDY, ::Val{:psd}; kwargs...)::GLMakie.Figure
    return _plot_study_psd(study; kwargs...)
end

function _plot_study_psd(
    study::NA.STUDY;
    ch::Union{String, Vector{String}},
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    db::Bool = true,
    band::Symbol = :se,
    subjects::Bool = false,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    frq::Symbol = :lin,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    _check_var(band, [:ci95, :se, :sd, :none], "band")
    _check_var(frq, [:lin, :log], "frq")
    m = _study_measure(study, :psd)
    d, idx = _study_measure_rows(study, m)
    chs = ch isa String ? [ch] : ch
    isempty(chs) && throw(ArgumentError("No channels selected."))
    chi = indexin(chs, m.labels)
    any(isnothing, chi) && throw(
        ArgumentError("Channels not in measure :psd: $(join(chs[isnothing.(chi)], ", "))."),
    )
    chi = Int64.(chi)
    length(unique(m.unit[chi])) == 1 ||
        throw(ArgumentError("All channels must have the same unit."))

    # frequencies
    f = m.f
    fsel = isnothing(flim) ? trues(length(f)) : (f .>= flim[1]) .& (f .<= flim[2])
    isnothing(flim) || flim[1] < flim[2] ||
        throw(ArgumentError("flim[1] must be < flim[2]."))
    frq === :log && (fsel .&= f .> 0)
    count(fsel) >= 2 || throw(ArgumentError("flim must contain at least 2 frequencies."))
    fi = findall(fsel)
    f = f[fi]

    # levels of the factor: subject spectra (subject × frequency)
    lv, S, subj = _study_level_avgs(m, d, idx, chi; factor, levels, condition, group, db)
    _check_groups(length(lv), "levels")
    S = [s[:, fi] for s in S]
    diff && length(lv) != 2 &&
        throw(ArgumentError("diff requires 2 levels (levels: $(join(lv, ", ")))."))
    within = factor in (:condition, :session)
    ga = [_ga_band(s, band) for s in S]
    diff && (gd = _level_diff(S, subj, within, band))

    # significant frequencies at the plotted channel(s)
    sig = nothing
    if !isnothing(stats)
        (haskey(stats, :kind) && stats.kind === :psd && haskey(stats, :mask)) ||
            throw(ArgumentError("stats must be a result of study_stats() for :psd."))
        stats = _study_stats_grid(stats, m)
        si = indexin(chs, stats.labels)
        any(isnothing, si) && throw(
            ArgumentError("Channels not in stats: $(join(chs[isnothing.(si)], ", "))."),
        )
        sig = vec(any(stats.mask[Int64.(si), :]; dims = 1))[fi]
    end

    # prepare plot
    GLMakie.activate!(; title = "plot(): study, psd")
    fig = GLMakie.Figure(; size = (900, 450))
    unit = m.unit[chi[1]]
    fl = factor === :condition ? "condition" : string(factor)
    ch_str = length(chs) == 1 ? chs[1] : "mean of $(length(chs)) channels"
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title,
        "Frequency [Hz]", db ? "Power [dB $(unit)²/Hz]" : "Power [$(unit)²/Hz]",
        "Group PSD, $ch_str, by $fl" *
        (
            band === :none ? "" :
            band === :ci95 ? " (95% CI)" : band === :sd ? " (± SD)" : " (± SE)"
        ),
    )
    ax = _lines_axis(fig; xlabel = xl, ylabel = yl, title = tt, xaxis = :frq, xscale = frq)

    # significant frequencies: shaded (behind the spectra)
    if !isnothing(sig)
        runs = _true_runs(sig)
        for (r, (a, b)) in enumerate(runs)
            # half a frequency step around the first and last significant frequency
            x1 = a > 1 ? (f[a - 1] + f[a]) / 2 : f[a]
            x2 = b < length(f) ? (f[b] + f[b + 1]) / 2 : f[b]
            x1 == x2 && (x2 = x1 + eps(x1))
            GLMakie.vspan!(
                ax, x1, x2;
                color = (mono ? :black : :red, 0.12),
                label = r == 1 ? "significant" : nothing,
            )
        end
        isempty(runs) && _info("No significant frequencies at the plotted channel(s).")
    end

    diff && GLMakie.hlines!(ax, 0; color = :gray, linewidth = 0.5)
    _group_lines!(
        ax, f, ga;
        labels = lv,
        colors = _group_colors(length(lv); mono = mono),
        band = band !== :none,
        subjects = subjects ? S : nothing,
        gd = diff ? gd : nothing,
        gd_label = diff ? "$(lv[1]) − $(lv[2])" : "",
    )
    GLMakie.xlims!(ax, f[1], f[end])

    leg && _side_legend!(fig, ax)

    gui && _hover_readout!(ax; xunits = "Hz")

    return fig
end

# subject ERPs of the levels of `factor`: level names, (subject × time) matrices (mean of the
# channels `chi`, bad channels left out) and the subject IDs of their rows
function _study_level_avgs(
    m, d::DataFrame, idx::Vector{Int64}, chi::Vector{Int64};
    factor::Symbol,
    levels::Union{Nothing, Vector{String}},
    condition::Union{Nothing, String},
    group::Union{Nothing, String},
    db::Bool = false,
)
    lv, A, ids = _study_level_data(m, d, idx; factor, levels, condition, group, db)
    return (lv, _level_avgs(A, ids, chi)...)
end

# mean of the channels `chi` in the levels `A` (subject × channel × time; IDs of the subjects:
# `ids`): (subject × time) matrices without the subjects without data, and the IDs of their rows
function _level_avgs(
    A::Vector{Array{Float64}}, ids::Vector{Vector{String}}, chi::Vector{Int64},
)::Tuple{Vector{Matrix{Float64}}, Vector{Vector{String}}}
    S = Matrix{Float64}[]
    subj = Vector{String}[]
    for l in eachindex(A)
        # mean of the channels (bad channels: NaN, left out)
        R = fill(NaN, size(A[l], 1), size(A[l], 3))
        for k in axes(A[l], 1), j in axes(A[l], 3)
            v = Base.filter(!isnan, @view A[l][k, chi, j])
            isempty(v) || (R[k, j] = mean(v))
        end
        # subjects without data of this level at these channels
        has = [!all(isnan, @view R[k, :]) for k in axes(R, 1)]
        push!(S, R[has, :])
        push!(subj, ids[l][has])
    end
    return S, subj
end

# difference of two levels (first − second) with its band: `within` subjects: the mean of the
# differences of the subjects with data of both levels, otherwise the difference of the grand
# averages; fewer than 2 subjects: an error or (`strict = false`) missing values
function _level_diff(
    S::Vector{Matrix{Float64}}, subj::Vector{Vector{String}}, within::Bool, band::Symbol;
    strict::Bool = true,
)::NamedTuple
    common = within ? intersect(subj[1], subj[2]) : String[]
    if !strict && (within ? length(common) : minimum(length, subj)) < 2
        x = fill(NaN, size(S[1], 2))
        return (m = x, ll = x, ul = x, n = 0)
    end
    within || return _ga_band_welch(S[1], S[2], band)
    length(common) >= 2 ||
        throw(ArgumentError("diff requires ≥ 2 subjects with data of both levels."))
    return _ga_band(
        S[1][indexin(common, subj[1]), :] .- S[2][indexin(common, subj[2]), :], band,
    )
end

# locations of the channels `chs` in a plane, in this order: from `locs` or of the first recording
function _study_grid_locs(
    study::NA.STUDY, d::DataFrame, chs::Vector{String}, locs::Union{Nothing, DataFrame},
)::DataFrame
    if isnothing(locs)
        obj = _silent(() -> load_neuro(_study_path(study, d.file[1])))
        return _plot_obj_locs(obj, Int64.(indexin(chs, labels(obj))))
    end
    r = indexin(chs, locs[!, :label])
    any(isnothing, r) && throw(
        ArgumentError("Channels not in locs: $(join(chs[isnothing.(r)], ", "))."),
    )
    return _locs_unit(locs)[Int64.(r), :]
end

# subject averages of the levels of `factor`: level names, (subject × channel × points...)
# arrays (subjects without data of the level are left out) and the subject IDs of their rows;
# `db`: powers converted to dB before averaging
function _study_level_data(
    m, d::DataFrame, idx::Vector{Int64};
    factor::Symbol,
    levels::Union{Nothing, Vector{String}},
    condition::Union{Nothing, String},
    group::Union{Nothing, String},
    db::Bool = false,
)
    X = selectdim(m.data, 1, idx)
    db && (X = map(x -> x > 0 ? 10 * log10(x) : NaN, X))
    within = factor in (:condition, :session)
    factor === :subject && throw(ArgumentError("factor must not be :subject."))
    within || factor in propertynames(d) ||
        throw(ArgumentError("Design table has no column $factor."))
    !within && !isnothing(group) &&
        throw(
            ArgumentError(
                "group selects subjects of within-subject factors; use levels for $factor.",
            ),
        )
    gsel = isnothing(group) ? trues(DataFrames.nrow(d)) : d.group .== group
    any(gsel) || throw(ArgumentError("No recordings of group $(repr(group))."))

    # condition of between-subject factors and sessions
    if factor !== :condition
        if isnothing(condition)
            length(m.conditions) == 1 || throw(
                ArgumentError(
                    "condition must be given (conditions: $(join(repr.(m.conditions), ", "))).",
                ),
            )
            condition = m.conditions[1]
        end
        c = only(_study_conditions(m, condition))
    elseif !isnothing(condition)
        throw(ArgumentError("condition is not used with factor = :condition (see levels)."))
    end

    all_lv = factor === :condition ? m.conditions : unique(string.(d[gsel, factor]))
    lv = isnothing(levels) ? all_lv : levels
    miss = setdiff(lv, all_lv)
    isempty(miss) || throw(
        ArgumentError(
            "Levels not found: $(join(repr.(miss), ", ")) (levels: $(join(repr.(all_lv), ", "))).",
        ),
    )

    A = Array{Float64}[]
    subj = Vector{String}[]
    for l in lv
        if factor === :condition
            sel = gsel
            Xc = selectdim(X, 2, only(_study_conditions(m, l)))
        else
            sel = gsel .& (string.(d[!, factor]) .== l)
            Xc = selectdim(X, 2, c)
        end
        # (subject, channel, points...); with factor = :session each recording is one row
        S = _study_subject_avg(Xc, d, sel, factor === :session)
        rows = findall(sel)
        ids =
            factor === :session ? string.(d.subject[rows]) :
            unique(string.(d.subject[rows]))
        has = [!all(isnan, selectdim(S, 1, k)) for k in axes(S, 1)]
        push!(A, S[has, ntuple(_ -> Colon(), ndims(S) - 1)...])
        push!(subj, ids[has])
    end
    return lv, A, subj
end

# grand average over the rows of `s` (subjects) with a band: 95% CI (t distribution), SE or SD
function _ga_band(s::AbstractMatrix, band::Symbol)
    mu, sd, n = _nanstats(s)
    se = sd ./ sqrt.(max.(n, 1))
    h =
        band === :ci95 ? se .* [nn > 1 ? quantile(TDist(nn - 1), 0.975) : NaN for nn in n] :
        band === :se ? se : band === :sd ? sd : zero(sd)
    return (m = mu, ll = mu .- h, ul = mu .+ h, n = isempty(n) ? 0 : maximum(n))
end

# difference of the grand averages of independent groups `s1` − `s2`; band: Welch standard
# error, 95% CI with the Welch-Satterthwaite degrees of freedom
function _ga_band_welch(s1::AbstractMatrix, s2::AbstractMatrix, band::Symbol)
    m1, sd1, n1 = _nanstats(s1)
    m2, sd2, n2 = _nanstats(s2)
    (minimum(n1) >= 2 && minimum(n2) >= 2) ||
        throw(ArgumentError("diff requires ≥ 2 subjects in each level."))
    v1 = sd1 .^ 2 ./ n1
    v2 = sd2 .^ 2 ./ n2
    se = sqrt.(v1 .+ v2)
    mu = m1 .- m2
    h = if band === :ci95
        df = (v1 .+ v2) .^ 2 ./ (v1 .^ 2 ./ (n1 .- 1) .+ v2 .^ 2 ./ (n2 .- 1))
        se .* [isfinite(f) && f > 0 ? quantile(TDist(f), 0.975) : NaN for f in df]
    elseif band === :se
        se
    else
        # (the difference of the means of independent groups has no subject-level SD)
        band === :sd && _info(
            "band = :sd: the difference of independent groups is drawn without a band.",
        )
        zero(se)
    end
    return (m = mu, ll = mu .- h, ul = mu .+ h, n = 0)
end

# (first, last) indices of the runs of `true` values
function _true_runs(x::AbstractVector{Bool})::Vector{Tuple{Int64, Int64}}
    runs = Tuple{Int64, Int64}[]
    a = 0
    for i in eachindex(x)
        if x[i] && a == 0
            a = i
        elseif !x[i] && a != 0
            push!(runs, (a, i - 1))
            a = 0
        end
    end
    a != 0 && push!(runs, (a, lastindex(x)))
    return runs
end

"""
    plot_study_stats(st; <keyword arguments>)

Plot the result of `study_stats()` as an image: the statistic (t or F) or the p-values at every channel × time point (`:avg`) or channel × frequency (`:psd`), or for `:tf`, `:itpc` and `:erds` at every frequency × time point of one channel. Significant points (`mask`) are outlined and/or the non-significant points are dimmed; channels can be ordered by region. Time windows and frequency bands (`windows`, `bands` of `study_stats()`) are labelled with their limits if there are at most 20 of them.

# Arguments

- `st::NamedTuple`: result of `study_stats()`
- `value::Symbol=:stat`: plotted value:
    - `:stat`: t (diverging color scale, symmetric around 0) or F statistic
    - `:p`: point-wise p-values, as -log₁₀(p)
    - `:p_adj`: corrected p-values, as -log₁₀(p) (for `correction = :cluster` the p-values of the clusters; points outside clusters are empty)
    - `:tfce`: TFCE scores (`correction = :tfce`; color scale as for `:stat`)
    - `:d`, `:g`, `:eta2`: effect size: Cohen's d, Hedges' g (t statistics), partial η² (see `effect_size()`)
    - `:r`, `:slope`: partial correlation coefficient and slope of a covariate (effects of covariates; diverging color scale)
- `sig::Symbol=:outline`: significant points: `:outline` (outline of the significant regions), `:dim` (non-significant points dimmed), `:both` or `:none`
- `order::Symbol=:region`: order of the channels: `:region` (standard 10-20/10-10 labels grouped into frontal, central, temporal, parietal and occipital regions, from left to right within a region; other channels follow in their order) or `:none` (the order of `st.labels`)
- `ch::Union{Nothing, String}=nothing`: channel of a `:tf`, `:itpc` or `:erds` result (frequency × time image)
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `cb_title::String="default"`: color bar title
- `cmap::Union{Nothing, Symbol}=nothing`: color map; `nothing`: `:bluesreds` for t statistics and their TFCE scores, otherwise `:viridis`
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: channel or frequency, time or frequency, and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_stats()`, `plot_study_clusters()`
"""
function plot_study_stats(
    st::NamedTuple;
    value::Symbol = :stat,
    sig::Symbol = :outline,
    order::Symbol = :region,
    ch::Union{Nothing, String} = nothing,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    cb_title::String = "default",
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    all(k -> haskey(st, k), (:kind, :test, :stat, :p, :p_adj, :mask, :labels, :levels)) ||
        throw(ArgumentError("st must be a result of study_stats()."))
    _check_var(value, [:stat, :p, :p_adj, :tfce, :r, :slope, :d, :g, :eta2], "value")
    value !== :tfce || st.correction === :tfce ||
        throw(
            ArgumentError("value = :tfce requires a result with correction = :tfce."),
        )
    value in (:r, :slope) && isempty(get(st, value, Float64[])) &&
        throw(
            ArgumentError(
                "value = :$value requires a result for the effect of a covariate (without factors with more than 2 levels).",
            ),
        )
    _check_var(sig, [:outline, :dim, :both, :none], "sig")
    _check_var(order, [:region, :none], "order")
    st.kind in _STUDY_PAIR_KINDS && throw(
        ArgumentError(
            "Results of :fc and :cor measures are plotted as matrices: plot_matrix(fc_matrix(st)).",
        ),
    )
    tf = st.kind in (:tf, :itpc, :erds)

    V =
        value === :stat ? st.stat :
        value === :tfce ? st.tfce :
        value === :p ? st.p :
        value === :p_adj ? st.p_adj :
        haskey(_ES_NAMES, value) ? _es_points(st, value) : st[value]
    M = st.mask
    if tf
        isnothing(ch) &&
            throw(ArgumentError("ch must be given for a :$(st.kind) result."))
        ci = findfirst(==(ch), st.labels)
        isnothing(ci) && throw(ArgumentError("Channel $ch not in st."))
        # (frequency, time) → x: time, y: frequency
        V = V[ci, :, :]
        M = M[ci, :, :]
        x, xt = _stats_points(st.t, get(st, :windows, []))
        y, yt = _stats_points(st.f, get(st, :bands, []))
        img = permutedims(V)
        msk = permutedims(M)
        ylab = String[]
    else
        isnothing(ch) ||
            throw(ArgumentError("ch is used only for a :tf, :itpc or :erds result."))
        x, xt =
            st.kind === :avg ? _stats_points(st.t, get(st, :windows, [])) :
            _stats_points(st.f, get(st, :bands, []))
        yt = String[]
        # channel order (bottom to top: the first channel at the top)
        ord = order === :region ? _region_order(st.labels) : collect(eachindex(st.labels))
        ord = reverse(ord)
        y = 1:length(ord)
        img = permutedims(V[ord, :])
        msk = permutedims(M[ord, :])
        ylab = st.labels[ord]
    end
    value in (:p, :p_adj) && (img = map(p -> isnan(p) ? NaN : -log10(max(p, eps())), img))

    # color scale
    is_t = _study_stats_t(st)
    fin = Base.filter(isfinite, img)
    vmax = isempty(fin) ? 1.0 : maximum(abs, fin)
    vmax > 0 || (vmax = 1.0)
    if value in (:stat, :tfce, :r, :slope, :d, :g) && is_t
        crange = (-vmax, vmax)
        cm = something(cmap, :bluesreds)
    else
        crange = (0.0, vmax)
        cm = something(cmap, :viridis)
    end

    stat_name = is_t ? "t" : "F"
    vname =
        value === :stat ? stat_name :
        value === :tfce ? "TFCE" :
        value === :p ? "-log₁₀(p)" :
        value === :p_adj ? "-log₁₀(p adj.)" : get(_ES_NAMES, value, string(value))
    lv = _study_stats_label(st)
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title,
        st.kind === :psd ? "Frequency [Hz]" : "Time [s]",
        tf ? "Frequency [Hz]" : "Channel",
        "$lv: $vname" * (tf ? ", $ch" : "") * " ($(st.test), correction: $(st.correction))",
    )
    cb_title == "default" && (cb_title = vname)

    # prepare plot
    GLMakie.activate!(; title = "plot_study_stats()")
    h = tf ? 450 : clamp(120 + 16 * length(y), 400, 1000)
    fig = GLMakie.Figure(; size = (900, h))
    ax = if tf
        _tfmap_axis(fig[1, 1]; xlabel = xl, ylabel = yl, title = tt)
    else
        # channels × time points or frequencies
        GLMakie.Axis(
            fig[1, 1];
            xlabel = xl,
            ylabel = yl,
            title = tt,
            _x_axis_kwargs(st.kind === :psd ? :frq : :time, :lin)...,
            yticks = (collect(y), ylab),
            yticklabelsize = length(y) > 64 ? 8 : 11,
            xautolimitmargin = (0, 0),
            yautolimitmargin = (0, 0),
            _AXIS_LOCK_KWARGS...,
        )
    end
    tf || _style_axis!(ax)
    # time windows, frequency bands
    isempty(xt) || (ax.xticks = (collect(x), xt); ax.xminorticksvisible = false)
    isempty(yt) || (ax.yticks = (collect(y), yt); ax.yminorticksvisible = false)
    length(xt) > 8 && (ax.xticklabelrotation = π / 4)
    hm = _tfmap!(ax, x, y, img; cmap = cm, mono = mono, crange = crange,
        nan_color = :lightgray)

    # non-significant points dimmed: a white, semi-transparent layer
    if sig in (:dim, :both)
        dim = map(m -> m ? NaN : 1.0, msk)
        GLMakie.heatmap!(
            ax, x, y, dim;
            colormap = [GLMakie.RGBAf(1, 1, 1, 0.65), GLMakie.RGBAf(1, 1, 1, 0.65)],
            colorrange = (0, 1), nan_color = :transparent,
        )
    end
    # outline of the significant regions
    sig in (:outline, :both) && _mask_contour!(ax, x, y, msk)

    # regions: separator lines and names on the right
    if !tf && order === :region
        reg = [_channel_region(l)[1] for l in ylab]
        bounds = [i + 0.5 for i = 1:(length(reg) - 1) if reg[i] != reg[i + 1]]
        isempty(bounds) || GLMakie.hlines!(ax, bounds; color = :black, linewidth = 1)
        if length(unique(reg)) > 1
            names = unique(reg)
            mids = [mean(findall(==(r), reg)) for r in names]
            ax_r = GLMakie.Axis(
                fig[1, 1];
                yaxisposition = :right,
                yticks = (mids, names),
                yticklabelsize = 11,
                ygridvisible = false,
                xgridvisible = false,
                _AXIS_LOCK_KWARGS...,
            )
            GLMakie.hidexdecorations!(ax_r)
            GLMakie.hidespines!(ax_r)
            GLMakie.linkyaxes!(ax, ax_r)
            GLMakie.linkxaxes!(ax, ax_r)
        end
    end

    # tight limits (half a point around the first and last points)
    GLMakie.limits!(ax, _cell_lims(x)..., _cell_lims(y)...)

    _colorbar!(fig[1, 2], hm; ax = ax, label = cb_title)

    gui && _hover_readout!(
        ax, tf ? (isempty(yt) ? nothing : yt) : ylab;
        xunits = st.kind === :psd ? "Hz" : "s", yunits = "Hz",
        xlabels = isempty(xt) ? nothing : xt,
    )

    return fig
end

# positions of the points `x` of a result of study_stats() on an axis and their labels: windows or
# bands `w` (at most 20) have the same width and are labelled with their limits; no labels: `x`
function _stats_points(x::AbstractVector, w::AbstractVector)
    (isempty(w) || length(w) > 20) && return x, String[]
    r(v) = (z = round(v; digits = 3); isinteger(z) ? string(Int64(z)) : string(z))
    return 1:length(w), ["$(r(a))–$(r(b))" for (a, b) in w]
end

# region of a channel label (standard 10-20/10-10 names, a reference such as "-A1" is
# ignored): (region name, rank of the region, rank of the label prefix, left-right position);
# other labels: ("other", 6, 0, 0)
function _channel_region(label::AbstractString)::Tuple{String, Int64, Int64, Int64}
    l = split(label, r"[-_ ]")[1]
    mt = match(r"^([A-Za-z]+?)(z|Z|\d+)$", l)
    isnothing(mt) && return ("other", 6, 0, 0)
    pre = uppercase(mt.captures[1])
    num = mt.captures[2]
    prefixes = ["FP", "AF", "F", "FC", "C", "FT", "T", "TP", "CP", "P", "PO", "O", "I"]
    regions = Dict(
        "FP" => 1, "AF" => 1, "F" => 1, "FC" => 2, "C" => 2, "FT" => 3, "T" => 3,
        "TP" => 3, "CP" => 4, "P" => 4, "PO" => 5, "O" => 5, "I" => 5,
    )
    names = ["frontal", "central", "temporal", "parietal", "occipital"]
    p_idx = findfirst(==(pre), prefixes)
    isnothing(p_idx) && return ("other", 6, 0, 0)
    # left (odd numbers, the most lateral first), midline (z), right (even numbers)
    pos = lowercase(num) == "z" ? 0 : (n = parse(Int64, num); isodd(n) ? -n : n)
    r = regions[pre]
    return (names[r], r, p_idx, pos)
end

# channel order by region (frontal → occipital), prefix and left-right position; other
# channels follow in their order
function _region_order(labels::AbstractVector{<:AbstractString})::Vector{Int64}
    key = [(_channel_region(l)[2:4]..., i) for (i, l) in enumerate(labels)]
    return sortperm(key)
end

"""
    plot(study, :topo, kind; <keyword arguments>)

Plot a topographic series of a study: topographical maps in consecutive time windows (`:avg`) or frequency bands (`:psd`), one row of maps for the grand average of each level of a factor (e.g. each group or condition), optionally a row for the difference of two levels and a row for the statistic of `study_stats()`. Channels significant at any point of a window (`mask` of `study_stats()`, e.g. the channels of the significant clusters) are marked in all maps of the window (as FieldTrip `ft_clusterplot`). Requires the measure (see `study_measure!()`) and channel locations.

The value of a channel in a window is the mean over the points of the window; the recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once. Bad channels (`NaN`) are left out of the averages; channels without data or locations are not drawn.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol=:avg`: measure: `:avg` (time windows) or `:psd` (frequency bands)
- `factor::Symbol=:condition`: factor whose levels are plotted: `:condition` or `:session` (within subjects), or a design column, e.g. `:group` (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `windows::Union{Nothing, Vector{<:Tuple{Real, Real}}}=nothing`: time windows in seconds (`:avg`) or frequency bands in Hz (`:psd`); `nothing`: consecutive windows of `width` in `lim`
- `width::Union{Nothing, Real}=nothing`: width of the consecutive windows; `nothing`: 1/6 of `lim`
- `lim::Union{Nothing, Tuple{Real, Real}}=nothing`: range of the consecutive windows; `nothing`: from 0 s to the end of the epoch (`:avg`) or all frequencies (`:psd`)
- `diff::Bool=false`: if `true`, add a row for the difference of the two plotted levels (first − second): for within-subject factors the mean of the differences of the subjects, for between-subject factors the difference of the grand averages
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the same measure: adds a row for its statistic (t or F, mean over the window) and marks the significant channels
- `db::Bool=true`: for `:psd`, average the power of each subject in dB
- `locs::Union{Nothing, DataFrame}=nothing`: channel locations; `nothing`: the locations of the first recording
- `title::String="default"`: plot title
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_measure!()`, `study_stats()`, `plot(study, :avg)`, `plot(study, :psd)`

# Examples

```julia
plot(study, :topo, :avg; width = 0.05, lim = (0, 0.5))
```
"""
function plot(
    study::NA.STUDY, ::Val{:topo}, kind::Symbol = :avg; kwargs...,
)::GLMakie.Figure
    return _plot_study_topo(study, kind; kwargs...)
end

function _plot_study_topo(
    study::NA.STUDY,
    kind::Symbol = :avg;
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    windows::Union{Nothing, Vector{<:Tuple{Real, Real}}} = nothing,
    width::Union{Nothing, Real} = nothing,
    lim::Union{Nothing, Tuple{Real, Real}} = nothing,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    db::Bool = true,
    locs::Union{Nothing, DataFrame} = nothing,
    title::String = "default",
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
)::GLMakie.Figure
    # validate
    kind = _study_kind(kind)
    _check_var(kind, [:avg, :psd], "kind")
    m = _study_measure(study, kind)
    d, idx = _study_measure_rows(study, m)
    db = db && kind === :psd
    x = kind === :avg ? m.t : m.f
    if !isnothing(stats)
        (haskey(stats, :kind) && haskey(stats, :mask) && haskey(stats, :stat)) ||
            throw(ArgumentError("stats must be a result of study_stats()."))
        stats.kind === kind ||
            throw(ArgumentError("stats must be a result of study_stats() for :$kind."))
        stats = _study_stats_grid(stats, m)
    end

    # windows and their points
    windows, pts = _topo_windows(
        x;
        windows = windows,
        width = width,
        lim = lim,
        dlim = kind === :avg ? (max(0.0, x[1]), x[end]) : (x[1], x[end]),
    )
    nw = length(windows)

    # channel locations: channels of the measure with locations
    if isnothing(locs)
        obj = _silent(() -> load_neuro(_study_path(study, d.file[1])))
        locs = obj.locs
    end
    DataFrames.nrow(locs) > 0 ||
        throw(
            ArgumentError(
                "Channel locations are empty: use load_locs() or the locs argument.",
            ),
        )
    locs = _locs_unit(locs)
    lrow = indexin(m.labels, locs[!, :label])
    chi = findall(!isnothing, lrow)
    length(chi) >= 3 ||
        throw(ArgumentError("At least 3 channels with locations are needed."))
    locs = locs[Int64.(lrow[chi]), :]
    length(unique(zip(locs.loc_radius, locs.loc_theta))) >= 3 || throw(
        ArgumentError(
            "Channel locations have no coordinates: use load_locs() or the locs argument.",
        ),
    )

    # values of the subjects in the windows: (subject, channel, window)
    lv, A, subj = _study_level_data(m, d, idx; factor, levels, condition, group, db)
    diff && length(lv) != 2 &&
        throw(ArgumentError("diff requires 2 levels (levels: $(join(lv, ", ")))."))
    function _win_means(a::AbstractArray)
        W = fill(NaN, size(a, 1), length(chi), nw)
        for k in axes(a, 1), (j, c) in enumerate(chi), w = 1:nw
            v = Base.filter(!isnan, @view a[k, c, pts[w]])
            isempty(v) || (W[k, j, w] = mean(v))
        end
        return W
    end
    W = [_win_means(a) for a in A]

    # maps: (name, values (channel, window), color range)
    unit = kind === :avg ? "[$(m.unit[chi[1]])]" : db ? "[dB]" : "[$(m.unit[chi[1]])²/Hz]"
    sym(v) = (
        vm = maximum(abs, Base.filter(isfinite, v); init = 0.0);
        vm > 0 ? (-vm, vm) : (-1.0, 1.0)
    )
    rng(v) = (
        f = Base.filter(isfinite, v);
        isempty(f) ? (-1.0, 1.0) :
        (e = extrema(f); e[1] < e[2] ? e : (e[1] - 1, e[2] + 1))
    )
    ga = [_nanstats(w)[1] for w in W]
    # one color range for the levels
    cr = kind === :avg ? sym(reduce(vcat, vec.(ga))) : rng(reduce(vcat, vec.(ga)))
    rows = [("$(lv[l])\n(n = $(length(subj[l])))", ga[l], cr, unit) for l in eachindex(lv)]
    if diff
        if factor in (:condition, :session)
            common = intersect(subj[1], subj[2])
            length(common) >= 1 ||
                throw(ArgumentError("diff requires subjects with data of both levels."))
            D =
                W[1][Int64.(indexin(common, subj[1])), :, :] .-
                W[2][Int64.(indexin(common, subj[2])), :, :]
            dv = _nanstats(D)[1]
        else
            dv = ga[1] .- ga[2]
        end
        push!(rows, ("$(lv[1]) − $(lv[2])", dv, sym(dv), unit))
    end
    sig = [Int64[] for _ = 1:nw]
    if !isnothing(stats)
        is_t = _study_stats_t(stats)
        sv = fill(NaN, length(chi), nw)
        for (j, c) in enumerate(chi), w = 1:nw
            v = Base.filter(!isnan, @view stats.stat[c, pts[w]])
            isempty(v) || (sv[j, w] = mean(v))
            any(@view stats.mask[c, pts[w]]) && push!(sig[w], j)
        end
        sl = _study_stats_label(stats)
        push!(
            rows,
            ("$(is_t ? "t" : "F")\n$sl", sv, is_t ? sym(sv) : (0.0, rng(sv)[2]), ""),
        )
        all(isempty, sig) && _info("No significant channels in the windows.")
    end

    # window labels
    function _wlabel(a, b)
        kind === :avg && ((a, b) = (1000a, 1000b))
        fmt(v) =
            isinteger(round(v; digits = 1)) ? string(round(Int64, v)) :
            string(round(v; digits = 1))
        return "$(fmt(a))–$(fmt(b)) $(kind === :avg ? "ms" : "Hz")"
    end

    fl = factor === :condition ? "condition" : string(factor)
    tt =
        title == "default" ?
        (kind === :avg ? "Grand average ERP" : "Grand average PSD") * " by $fl" *
        (
            isnothing(stats) ? "" :
            ", significant channels marked ($(stats.test), correction: $(stats.correction))"
        ) :
        title
    fig = _plot_topo_series(
        rows,
        [_wlabel(w...) for w in windows],
        locs;
        sig = sig,
        title = tt,
        cmap = cmap,
        mono = mono,
        wtitle = "plot(): study, topo",
    )

    return fig
end

"""
    plot(study, :tf; <keyword arguments>)

Plot group time-frequency maps of a study: the mean time-frequency power (dB) of each level of a factor (e.g. each group or condition) and optionally the difference of two levels, for one channel or averaged over channels (e.g. a channel cluster). The significant points of `study_stats()` are outlined (cluster contours). Requires the `:tf` measure (see `study_measure!()`).

The recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once. The power of each subject is converted to dB before averaging (`db = true`) and, with a baseline `bl`, expressed as the change from the mean of the baseline at each frequency. With several channels, the map of each subject is the mean of the channels; bad channels of a subject (`NaN`) are left out of its mean.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged (e.g. the channels of a cluster)
- `factor::Symbol=:condition`: factor whose levels are plotted: `:condition` or `:session` (within subjects), or a design column, e.g. `:group` (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `db::Bool=true`: average the power of the subjects in dB
- `bl::Union{Nothing, Tuple{Real, Real}}=nothing`: baseline window in seconds; the mean of the baseline at each frequency is subtracted from the map of each subject (with `db = true`: change in dB)
- `diff::Bool=false`: if `true`, add the map of the difference of the two plotted levels (first − second): for within-subject factors the mean of the differences of the subjects with data of both levels, for between-subject factors the difference of the means
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the `:tf` measure; its significant points (`mask`) at the plotted channel(s) (with several channels: at any of them) are outlined in all maps
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits; `nothing`: all frequencies
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time limits; `nothing`: the whole epoch
- `title::String="default"`: plot title
- `cmap::Union{Nothing, Symbol}=nothing`: color map of the levels; `nothing`: `:viridis`, or `:bluesreds` with a baseline (the difference map: always `:bluesreds`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_measure!()`, `study_stats()`, `plot(study, :erds)`
"""
function plot(study::NA.STUDY, ::Val{:tf}; kwargs...)::GLMakie.Figure
    return _plot_study_tf(study; kwargs...)
end

function _plot_study_tf(
    study::NA.STUDY;
    ch::Union{String, Vector{String}},
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    db::Bool = true,
    bl::Union{Nothing, Tuple{Real, Real}} = nothing,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "default",
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    return _plot_study_maps(study, :tf; ch, factor, levels, condition, group, db, bl,
        diff, stats, flim, tlim, title, cmap, mono, gui)
end

"""
    plot(study, :itpc; <keyword arguments>)

Plot group ITPC (inter-trial phase clustering) maps of a study: the mean ITPC (or ITPC z) at every frequency × time point of each level of a factor (e.g. each group or condition) and optionally the difference of two levels, for one channel or averaged over channels. The significant points of `study_stats()` are outlined (cluster contours). Requires the `:itpc` measure (see `study_measure!()`).

The recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once. With a baseline `bl`, the map of each subject is expressed as the change from the mean of the baseline at each frequency. With several channels, the map of each subject is the mean of the channels; bad channels of a subject (`NaN`) are left out of its mean.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged (e.g. the channels of a cluster)
- `factor::Symbol=:condition`: factor whose levels are plotted: `:condition` or `:session` (within subjects), or a design column, e.g. `:group` (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `bl::Union{Nothing, Tuple{Real, Real}}=nothing`: baseline window in seconds; the mean of the baseline at each frequency is subtracted from the map of each subject
- `diff::Bool=false`: if `true`, add the map of the difference of the two plotted levels (first − second): for within-subject factors the mean of the differences of the subjects with data of both levels, for between-subject factors the difference of the means
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the `:itpc` measure; its significant points (`mask`) at the plotted channel(s) (with several channels: at any of them) are outlined in all maps
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits; `nothing`: all frequencies
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time limits; `nothing`: the whole epoch
- `title::String="default"`: plot title
- `cmap::Union{Nothing, Symbol}=nothing`: color map of the levels; `nothing`: `:viridis`, or `:bluesreds` with a baseline (the difference map: always `:bluesreds`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_measure!()`, `study_stats()`, `plot(study, :tf)`
"""
function plot(study::NA.STUDY, ::Val{:itpc}; kwargs...)::GLMakie.Figure
    return _plot_study_itpc(study; kwargs...)
end

function _plot_study_itpc(
    study::NA.STUDY;
    ch::Union{String, Vector{String}},
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    bl::Union{Nothing, Tuple{Real, Real}} = nothing,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "default",
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    return _plot_study_maps(study, :itpc; ch, factor, levels, condition, group,
        db = false, bl, diff, stats, flim, tlim, title, cmap, mono, gui)
end

"""
    plot(study, :erds; <keyword arguments>)

Plot group ERD/ERS (event-related desynchronization/synchronization, see `erds_tf()`) maps of a study: the mean ERD/ERS (% change from the baseline of the measure) at every frequency × time point of each level of a factor (e.g. each group or condition) and optionally the difference of two levels, for one channel or averaged over channels. The significant points of `study_stats()` are outlined (cluster contours). Requires the `:erds` measure (see `study_measure!()`).

The recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once. With several channels, the map of each subject is the mean of the channels; bad channels of a subject (`NaN`) are left out of its mean.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged (e.g. the channels of a cluster)
- `factor::Symbol=:condition`: factor whose levels are plotted: `:condition` or `:session` (within subjects), or a design column, e.g. `:group` (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `diff::Bool=false`: if `true`, add the map of the difference of the two plotted levels (first − second): for within-subject factors the mean of the differences of the subjects with data of both levels, for between-subject factors the difference of the means
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the `:erds` measure; its significant points (`mask`) at the plotted channel(s) (with several channels: at any of them) are outlined in all maps
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency limits; `nothing`: all frequencies
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time limits; `nothing`: all time points
- `title::String="default"`: plot title
- `cmap::Union{Nothing, Symbol}=nothing`: color map of the levels; `nothing`: `:bluesreds` (the difference map: always `:bluesreds`)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: frequency, time and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_measure!()`, `study_stats()`, `plot(study, :tf)`
"""
function plot(study::NA.STUDY, ::Val{:erds}; kwargs...)::GLMakie.Figure
    return _plot_study_erds(study; kwargs...)
end

function _plot_study_erds(
    study::NA.STUDY;
    ch::Union{String, Vector{String}},
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "default",
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    return _plot_study_maps(study, :erds; ch, factor, levels, condition, group,
        db = false, bl = nothing, diff, stats, flim, tlim, title, cmap, mono, gui)
end

# frequency × time maps of the levels of a factor (plot(study, :tf), plot(study, :itpc),
# plot(study, :erds))
function _plot_study_maps(
    study::NA.STUDY,
    kind::Symbol;
    ch::Union{String, Vector{String}},
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    db::Bool = true,
    bl::Union{Nothing, Tuple{Real, Real}} = nothing,
    diff::Bool = false,
    stats::Union{Nothing, NamedTuple} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    title::String = "default",
    cmap::Union{Nothing, Symbol} = nothing,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    kind = _study_kind(kind)
    m = _study_measure(study, kind)
    d, idx = _study_measure_rows(study, m)
    chs = ch isa String ? [ch] : ch
    isempty(chs) && throw(ArgumentError("No channels selected."))
    chi = indexin(chs, m.labels)
    any(isnothing, chi) && throw(
        ArgumentError(
            "Channels not in measure :$kind: $(join(chs[isnothing.(chi)], ", ")).",
        ),
    )
    chi = Int64.(chi)
    length(unique(m.unit[chi])) == 1 ||
        throw(ArgumentError("All channels must have the same unit."))
    function _sel(v, lim, name)
        isnothing(lim) && return collect(eachindex(v))
        lim[1] < lim[2] || throw(ArgumentError("$name[1] must be < $name[2]."))
        i = findall(x -> lim[1] <= x <= lim[2], v)
        length(i) >= 2 || throw(ArgumentError("$name must contain at least 2 points."))
        return i
    end
    fi = _sel(m.f, flim, "flim")
    ti = _sel(m.t, tlim, "tlim")
    bi = nothing
    if !isnothing(bl)
        bl[1] < bl[2] || throw(ArgumentError("bl[1] must be < bl[2]."))
        bi = findall(x -> bl[1] <= x <= bl[2], m.t)
        isempty(bi) && throw(ArgumentError("Baseline $bl contains no time points."))
    end

    # subject maps (subject × frequency × time): mean of the channels, baseline subtracted
    lv, A, subj = _study_level_data(m, d, idx; factor, levels, condition, group, db)
    diff && length(lv) != 2 &&
        throw(ArgumentError("diff requires 2 levels (levels: $(join(lv, ", ")))."))
    S = map(A) do a
        R = fill(NaN, size(a, 1), size(a, 3), size(a, 4))
        for k in axes(a, 1), i in axes(a, 3), j in axes(a, 4)
            v = Base.filter(!isnan, @view a[k, chi, i, j])
            isempty(v) || (R[k, i, j] = mean(v))
        end
        if !isnothing(bi)
            for k in axes(R, 1), i in axes(R, 2)
                v = Base.filter(!isnan, @view R[k, i, bi])
                R[k, i, :] .-= isempty(v) ? NaN : mean(v)
            end
        end
        return R[:, fi, ti]
    end
    # subjects without data at these channels
    keep = [[!all(isnan, @view s[k, :, :]) for k in axes(s, 1)] for s in S]
    subj = [subj[l][keep[l]] for l in eachindex(S)]
    S = [S[l][keep[l], :, :] for l in eachindex(S)]
    any(isempty, S) &&
        throw(ArgumentError("A level has no subjects with data at the channel(s)."))
    maps = [_nanstats(s)[1] for s in S]
    if diff
        if factor in (:condition, :session)
            common = intersect(subj[1], subj[2])
            isempty(common) &&
                throw(ArgumentError("diff requires subjects with data of both levels."))
            dm = _nanstats(
                S[1][Int64.(indexin(common, subj[1])), :, :] .-
                S[2][Int64.(indexin(common, subj[2])), :, :],
            )[1]
        else
            dm = maps[1] .- maps[2]
        end
    end

    # significant points at the plotted channel(s)
    sig = nothing
    if !isnothing(stats)
        (haskey(stats, :kind) && stats.kind === kind && haskey(stats, :mask)) ||
            throw(ArgumentError("stats must be a result of study_stats() for :$kind."))
        stats = _study_stats_grid(stats, m)
        si = indexin(chs, stats.labels)
        any(isnothing, si) && throw(
            ArgumentError("Channels not in stats: $(join(chs[isnothing.(si)], ", "))."),
        )
        sig = dropdims(any(stats.mask[Int64.(si), :, :]; dims = 1); dims = 1)[fi, ti]
        any(sig) || _info("No significant points at the plotted channel(s).")
    end

    # color ranges: one for the levels, one for the difference
    fin(v) = Base.filter(isfinite, v)
    function sym(v)
        vm = maximum(abs, fin(v); init = 0.0)
        return vm > 0 ? (-vm, vm) : (-1.0, 1.0)
    end
    function rng(v)
        f = fin(v)
        isempty(f) && return (0.0, 1.0)
        e = extrema(f)
        return e[1] < e[2] ? e : (e[1] - 1, e[2] + 1)
    end
    all_m = reduce(vcat, vec.(maps))
    # diverging scale for changes from the baseline
    cr = isnothing(bl) && kind !== :erds ? rng(all_m) : sym(all_m)
    cm = something(cmap, isnothing(bl) && kind !== :erds ? :viridis : :bluesreds)
    unit = m.unit[chi[1]]
    if kind === :erds
        cb_lbl = isnothing(bl) ? "ERD/ERS [%]" : "ERD/ERS change [%]"
        d_lbl = "Difference [%]"
    elseif kind === :itpc
        iv = get(m.params, :z, false) ? "ITPC z" : "ITPC"
        cb_lbl = isnothing(bl) ? iv : "$iv change"
        d_lbl = "Difference [$iv]"
    else
        cb_lbl =
            db ? (isnothing(bl) ? "Power [dB $(unit)²/Hz]" : "Power change [dB]") :
            (isnothing(bl) ? "Power [$(unit)²/Hz]" : "Power change [$(unit)²/Hz]")
        d_lbl = db ? "Difference [dB]" : "Difference [$(unit)²/Hz]"
    end

    # prepare plot
    GLMakie.activate!(;
        title = kind === :itpc ? "plot(): study, itpc" :
                kind === :erds ? "plot(): study, erds" : "plot(): study, tf",
    )
    np = length(maps) + diff
    fig = GLMakie.Figure(; size = (80 + np * 300 + (diff ? 160 : 80), 420))
    fl = factor === :condition ? "condition" : string(factor)
    ch_str = length(chs) == 1 ? chs[1] : "mean of $(length(chs)) channels"
    tt =
        title == "default" ?
        (
            kind === :itpc ? "Group ITPC" :
            kind === :erds ? "Group ERD/ERS" : "Group time-frequency power"
        ) *
        ", $ch_str, by $fl" *
        (
            isnothing(stats) ? "" :
            "\nsignificant points outlined ($(stats.test), correction: $(stats.correction))"
        ) :
        title
    t = m.t[ti]
    f = m.f[fi]
    function _panel!(pos, M, name, crange, pcmap, first, units)
        ax = _tfmap_axis(
            pos;
            xlabel = "Time [s]",
            ylabel = first ? "Frequency [Hz]" : "",
            title = name,
        )
        first || GLMakie.hideydecorations!(ax; grid = false, ticks = false)
        hm = _tfmap!(ax, t, f, permutedims(M); cmap = pcmap, mono = mono,
            crange = crange, nan_color = :lightgray)
        isnothing(sig) || _mask_contour!(ax, t, f, permutedims(sig))
        t[1] < 0 < t[end] &&
            GLMakie.vlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        GLMakie.limits!(ax, _cell_lims(t)..., _cell_lims(f)...)
        gui && _hover_readout!(ax, nothing, units; xunits = "s", yunits = "Hz")
        return hm, ax
    end
    hm = nothing
    ax = nothing
    for (l, M) in enumerate(maps)
        hm, ax = _panel!(
            fig[1, l], M, "$(lv[l]) (n = $(length(subj[l])))", cr, cm, l == 1,
            _label_units(cb_lbl),
        )
    end
    _colorbar!(fig[1, length(maps) + 1], hm; ax = ax, label = cb_lbl)
    if diff
        hd, ax_d = _panel!(fig[1, length(maps) + 2], dm, "$(lv[1]) − $(lv[2])", sym(dm),
            :bluesreds, false, _label_units(d_lbl))
        _colorbar!(fig[1, length(maps) + 3], hd; ax = ax_d, label = d_lbl)
    end
    # (after the panels: spans all columns)
    isempty(tt) ||
        GLMakie.Label(fig[0, :], tt; fontsize = 16, font = :bold, tellwidth = false)

    return fig
end

"""
    plot_study_clusters(st; <keyword arguments>)

Plot the clusters of a cluster-based permutation test of a study measure (`study_stats()` with `correction = :cluster`, see `cluster_summary()`):

- left: extent of the clusters in time (`:avg`), frequency (`:psd`) or both (`:tf`, `:itpc`, `:erds`: bounding boxes), labelled with their number of channels and p-value; positive clusters red, negative blue (F-tests: red); non-significant clusters light
- right: the permutation null distribution of the maximal cluster mass (histogram), the observed cluster masses (absolute values; vertical lines labelled with the cluster number) and the 95th percentile of the null distribution (dashed)

# Arguments

- `st::NamedTuple`: result of `study_stats()` with `correction = :cluster`
- `n::Int64=10`: maximal number of clusters drawn (those with the smallest p-values)
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_stats()`, `cluster_summary()`, `plot_study_stats()`, `plot(study, :values)`
"""
function plot_study_clusters(
    st::NamedTuple;
    n::Int64 = 10,
    title::String = "default",
    mono::Bool = false,
)::GLMakie.Figure
    haskey(st, :kind) && st.kind in _STUDY_PAIR_KINDS &&
        throw(
            ArgumentError(
                "Clusters of :fc and :cor measures: see cluster_summary() and plot_matrix(fc_matrix(st; value = :mask)).",
            ),
        )
    get(st, :correction, :cluster) === :cluster || throw(
        ArgumentError("st must be a result of study_stats() with correction = :cluster."),
    )
    cs = cluster_summary(st)
    haskey(st, :null) && !isempty(st.null) ||
        throw(ArgumentError("st has no null distribution (run study_stats() again)."))
    n >= 1 || throw(ArgumentError("n must be ≥ 1."))
    cs = first(cs, n)
    nc = DataFrames.nrow(cs)
    is_t = _study_stats_t(st)

    pos_c = mono ? :black : :red
    neg_c = mono ? :gray40 : :blue
    col(r) = (r.sign < 0 && is_t ? neg_c : pos_c, r.significant ? 0.8 : 0.25)
    pstr(p) = p < 0.001 ? "p < 0.001" : "p = $(round(p; digits = 3))"

    GLMakie.activate!(; title = "plot_study_clusters()")
    fig = GLMakie.Figure(; size = (1100, 450))
    lv = _study_stats_label(st)
    tt =
        title == "default" ?
        "Clusters, $lv ($(st.test), $(length(st.null)) permutations)" : title

    # extent of the clusters
    x_name = st.kind === :psd ? "Frequency [Hz]" : "Time [s]"
    ax1 = GLMakie.Axis(
        fig[1, 1];
        xlabel = x_name,
        ylabel = st.kind in (:tf, :itpc, :erds) ? "Frequency [Hz]" : "Cluster",
        title = "Extent",
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax1)
    if st.kind in (:tf, :itpc, :erds)
        for r in eachrow(cs)
            dt = _cell_half(st.t, get(st, :windows, []))
            df = _cell_half(st.f, get(st, :bands, []))
            rect = GLMakie.Rect2f(r.t_start - dt, r.f_start - df,
                r.t_end - r.t_start + 2dt, r.f_end - r.f_start + 2df)
            GLMakie.poly!(ax1, rect; color = col(r), strokecolor = :black, strokewidth = 1)
            GLMakie.text!(ax1, r.t_start - dt, r.f_end + df;
                text = "$(r.id): $(r.n_channels) ch, $(pstr(r.p))",
                align = (:left, :bottom), fontsize = 10)
        end
        GLMakie.limits!(ax1, _cell_lims(st.t, get(st, :windows, []))...,
            _cell_lims(st.f, get(st, :bands, []))...)
    else
        x = st.kind === :psd ? st.f : st.t
        a, b = st.kind === :psd ? (:f_start, :f_end) : (:t_start, :t_end)
        xw = st.kind === :psd ? get(st, :bands, []) : get(st, :windows, [])
        dx = _cell_half(x, xw)
        xl = _cell_lims(x, xw)
        for (i, r) in enumerate(eachrow(cs))
            y = nc - i + 1
            GLMakie.lines!(ax1, [r[a] - dx, r[b] + dx], [y, y];
                color = col(r), linewidth = 14, linecap = :butt)
            # (left of the bar if it ends in the right third of the axis)
            right = r[b] > xl[1] + 2 * (xl[2] - xl[1]) / 3
            GLMakie.text!(ax1, right ? r[a] - dx : r[b] + dx, y;
                text = right ? "$(r.n_channels) ch, $(pstr(r.p))  " :
                       "  $(r.n_channels) ch, $(pstr(r.p))",
                align = (right ? :right : :left, :center), fontsize = 10)
        end
        ax1.yticks = (collect(nc:-1:1), string.(cs.id))
        GLMakie.limits!(ax1, xl..., 0.4, max(nc, 1) + 0.6)
    end
    nc == 0 && GLMakie.text!(ax1, 0.5, 0.5; text = "no clusters", space = :relative,
        align = (:center, :center))

    # null distribution and observed masses
    ax2 = GLMakie.Axis(
        fig[1, 2];
        xlabel = "Maximal cluster mass (|$(is_t ? "t" : "F")| sum)",
        ylabel = "Permutations",
        title = "Null distribution",
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax2)
    # histogram over the range of the null distribution and the observed masses
    lo, hi = extrema(vcat(st.null, abs.(cs.mass)))
    hi > lo || (hi = lo + 1)
    edges = range(lo, hi; length = 41)
    cnt = zeros(Int64, 40)
    for v in st.null
        cnt[clamp(searchsortedlast(edges, v), 1, 40)] += 1
    end
    GLMakie.barplot!(ax2, collect(edges[1:(end - 1)]) .+ step(edges) / 2, cnt;
        width = step(edges), gap = 0, color = (:gray, 0.6),
        strokecolor = :gray30, strokewidth = 0.5, label = "null")
    ytop = maximum(cnt)
    q = quantile(st.null, 0.95)
    GLMakie.vlines!(ax2, q; color = :black, linestyle = :dash, linewidth = 1.5,
        label = "95th percentile")
    for (i, r) in enumerate(eachrow(cs))
        GLMakie.vlines!(ax2, abs(r.mass); color = (col(r)[1], r.significant ? 1.0 : 0.4),
            linewidth = 2)
        # (labels in 3 staggered rows)
        GLMakie.text!(ax2, abs(r.mass), (1.03 + 0.07 * mod(i - 1, 3)) * ytop;
            text = string(r.id), align = (:center, :bottom), fontsize = 10)
    end
    GLMakie.ylims!(ax2, 0, 1.3 * ytop)
    GLMakie.axislegend(
        ax2;
        position = :rc,
        labelsize = 10,
        backgroundcolor = (:white, 0.85),
    )

    GLMakie.Label(fig[0, :], tt; fontsize = 16, font = :bold, tellwidth = false)

    return fig
end

# shared arguments of plot(study, :values) and plot(study, :covariate)
const _STUDY_VALUES_DOC = """
- `ch::Union{Nothing, String, Vector{String}}=nothing`: channel(s) averaged, for `:fc` and `:cor` channel pair(s) (e.g. `"Fp1 – Fp2"`); `nothing`: all channels (pairs)
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time window in seconds (`:avg`, `:tf`, `:itpc`, `:erds`, `:fc`, `:cor` with time points; lags for `:xcor`, `:xcov`, `:acor`, `:acov`); `nothing`: the whole epoch (all lags)
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequency band in Hz (`:psd`, `:tf`, `:itpc`, `:erds`, `:fc` with frequencies); `nothing`: all frequencies
- `stats::Union{Nothing, NamedTuple}=nothing`: result of `study_stats()` for the same measure: the mean over the points of a cluster (`correction = :cluster`, see `cluster`) or over the significant points, instead of `ch`, `tlim` and `flim`
- `cluster::Union{Nothing, Int64}=nothing`: cluster ID (see `cluster_summary()`); `nothing`: the cluster with the smallest p-value
- `db::Bool=true`: for `:psd` and `:tf`, average the power of each subject in dB"""

# y-axis label of subject-level values (`m`: the measure)
function _study_values_label(kind::Symbol, unit::String, db::Bool, m)::String
    kind === :avg && return "Mean amplitude [$unit]"
    kind === :itpc && return "Mean ITPC"
    kind === :erds && return "Mean ERD/ERS [%]"
    kind in _STUDY_PAIR_KINDS && return "Mean $(_study_kind_name(kind, m))"
    return db ? "Mean power [dB $(unit)²/Hz]" : "Mean power [$(unit)²/Hz]"
end

# name of the measure in plot titles
_study_kind_name(kind::Symbol, m) =
    kind === :avg ? "ERP" :
    kind === :psd ? "PSD" :
    kind === :itpc ? "ITPC" :
    kind === :erds ? "ERD/ERS" :
    kind in _STUDY_PAIR_KINDS ? get(_FC_NAMES, m.fun, uppercase(string(m.fun))) : "TF power"

# names of FC and correlation measures in plot labels
const _FC_NAMES = Dict(
    :wpli => "wPLI", :iplv => "iPLV", :dpli => "dPLI", :aecor => "AEC",
    :escor => "ESC", :corm => "correlation", :cosim => "cosine similarity",
    :mutual_information => "mutual information", :coherence => "MSC",
    :imcoh => "imaginary coherence", :wcoherence => "wavelet MSC",
    :granger => "Granger causality", :granger_spectral => "spectral Granger causality",
    :transfer_entropy => "transfer entropy (bits)",
    :corr => "correlation", :covm => "covariance", :xcor => "cross-correlation",
    :xcov => "cross-covariance", :acor => "autocorrelation", :acov => "autocovariance",
)

"""
    plot(study, :values, kind; <keyword arguments>)

Plot subject-level values of a study measure (see `study_values()`): the mean of the measure over channels and a time window or frequency band, or over the points of a cluster of `study_stats()` (e.g. the mean amplitude of a cluster), one point per subject, by the levels of a factor (e.g. groups or conditions) as strip, box or violin plots. For within-subject factors the points of one subject are connected by lines.

The recordings of one subject are averaged first (unless `factor = :session`), so each subject counts once.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure (`:avg`, `:psd`, `:tf`, `:itpc`, `:erds` or the name of an `:fc` or `:cor` measure)
$(_STUDY_VALUES_DOC)
- `factor::Symbol=:condition`: factor: `:condition` or `:session` (within subjects), or a column of the design table, e.g. `:group` or a categorical covariate (between subjects)
- `levels::Union{Nothing, Vector{String}}=nothing`: levels to plot, in this order; `nothing`: all levels
- `condition::Union{Nothing, String}=nothing`: condition (between-subject factors and `:session`); may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group (within-subject factors); `nothing`: all subjects
- `type::Symbol=:box`: `:strip` (points and the mean), `:box` (box plots and points) or `:violin` (violin plots and points)
- `lines::Bool=true`: for within-subject factors, connect the points of one subject
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: subject and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_values()`, `study_stats()`, `plot(study, :covariate)`

# Examples

```julia
plot(study, :values, :avg; ch = "Pz", tlim = (0.3, 0.5), type = :violin)
```
"""
function plot(
    study::NA.STUDY, ::Val{:values}, kind::Symbol; kwargs...,
)::GLMakie.Figure
    return _plot_study_values(study, kind; kwargs...)
end

function _plot_study_values(
    study::NA.STUDY,
    kind::Symbol;
    ch::Union{Nothing, String, Vector{String}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    stats::Union{Nothing, NamedTuple} = nothing,
    cluster::Union{Nothing, Int64} = nothing,
    db::Bool = true,
    factor::Symbol = :condition,
    levels::Union{Nothing, Vector{String}} = nothing,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    type::Symbol = :box,
    lines::Bool = true,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    _check_var(type, [:strip, :box, :violin], "type")
    kind = _study_kind(kind)
    m = _study_measure(study, kind)
    within = factor in (:condition, :session)
    factor === :subject && throw(ArgumentError("factor must not be :subject."))
    !within && !isnothing(group) &&
        throw(
            ArgumentError(
                "group selects subjects of within-subject factors; use levels for $factor.",
            ),
        )
    if factor === :condition
        isnothing(condition) ||
            throw(
                ArgumentError(
                    "condition is not used with factor = :condition (see levels).",
                ),
            )
    elseif isnothing(condition)
        length(m.conditions) == 1 || throw(
            ArgumentError(
                "condition must be given (conditions: $(join(repr.(m.conditions), ", "))).",
            ),
        )
        condition = m.conditions[1]
    end
    v = _study_values(study, kind; ch, tlim, flim, stats, cluster, condition,
        db, sessions = factor === :session)
    df = v.df
    factor in propertynames(df) ||
        throw(ArgumentError("Design table has no column $factor."))
    if !isnothing(group)
        df = df[df.group .== group, :]
        DataFrames.nrow(df) > 0 ||
            throw(ArgumentError("No subjects of group $(repr(group))."))
    end
    df = df[.!ismissing.(df[!, factor]), :]
    col = string.(df[!, factor])
    all_lv = factor === :condition ? Base.filter(in(col), m.conditions) : unique(col)
    lv = isnothing(levels) ? all_lv : levels
    miss = setdiff(lv, all_lv)
    isempty(miss) || throw(
        ArgumentError(
            "Levels not found: $(join(repr.(miss), ", ")) (levels: $(join(repr.(all_lv), ", "))).",
        ),
    )
    isempty(lv) && throw(ArgumentError("No levels to plot."))
    if !within
        # a subject must belong to one level
        for s in unique(df.subject)
            length(unique(col[df.subject .== s])) == 1 || throw(
                ArgumentError(
                    "Subject $s has several levels of $factor (a within-subject factor?).",
                ),
            )
        end
    end

    # points: x offsets of the subjects (the same in all levels, so that lines are parallel)
    subj = sort(unique(df.subject))
    ns = length(subj)
    off = Dict(
        s => ns > 1 ? -0.15 + 0.3 * (k - 1) / (ns - 1) : 0.0 for (k, s) in enumerate(subj)
    )
    vals = [df.value[col .== l] for l in lv]
    ids = [df.subject[col .== l] for l in lv]

    # prepare plot
    GLMakie.activate!(; title = "plot(): study, values")
    fig = GLMakie.Figure(; size = (max(700, 300 + 120 * length(lv)), 500))
    fl = factor === :condition ? "condition" : string(factor)
    kn = _study_kind_name(v.kind, v.m)
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title,
        factor === :condition ? "Condition" : uppercasefirst(string(factor)),
        _study_values_label(v.kind, v.unit, v.db, v.m),
        "$kn, $(v.desc), by $fl" * (factor === :condition ? "" : ", condition $condition"),
    )
    ax = GLMakie.Axis(
        fig[1, 1];
        xlabel = xl,
        ylabel = yl,
        title = tt,
        xticks = (
            collect(eachindex(lv)),
            ["$(l)\n(n = $(length(vals[i])))" for (i, l) in enumerate(lv)],
        ),
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax)
    kind === :avg && GLMakie.hlines!(ax, 0; color = :gray, linewidth = 0.5)
    colors = _group_colors(length(lv); mono = mono)

    # distributions
    for (l, y) in enumerate(vals)
        isempty(y) && continue
        if type === :box
            GLMakie.boxplot!(ax, fill(l, length(y)), y; width = 0.5, show_outliers = false,
                color = (colors[l], 0.3), strokecolor = colors[l],
                strokewidth = 1, mediancolor = colors[l], whiskercolor = colors[l])
        elseif type === :violin && length(y) >= 2
            GLMakie.violin!(ax, fill(l, length(y)), y; width = 0.7,
                color = (colors[l], 0.3),
                strokecolor = colors[l], strokewidth = 1)
        end
    end

    # lines connecting the levels of a subject
    if within && lines && length(lv) >= 2
        for s in subj
            xs = Float64[]
            ys = Float64[]
            for l in eachindex(lv)
                k = findfirst(==(s), ids[l])
                isnothing(k) && continue
                push!(xs, l + off[s])
                push!(ys, vals[l][k])
            end
            # drawn above the distributions (transparent plots are drawn last in
            # GLMakie)
            length(xs) >= 2 && GLMakie.translate!(
                GLMakie.lines!(ax, xs, ys; color = (:gray, 0.6), linewidth = 1), 0, 0,
                10,
            )
        end
    end

    # points and (strip) the means
    for (l, y) in enumerate(vals)
        isempty(y) && continue
        GLMakie.translate!(
            GLMakie.scatter!(ax, [l + off[s] for s in ids[l]], y; color = colors[l],
                markersize = 9, strokecolor = :black, strokewidth = 0.5),
            0, 0, 20,
        )
        type === :strip && GLMakie.translate!(
            GLMakie.lines!(ax, [l - 0.25, l + 0.25], fill(mean(y), 2);
                color = :black, linewidth = 2.5),
            0, 0, 20,
        )
    end
    GLMakie.xlims!(ax, 0.4, length(lv) + 0.6)

    # subject and value under the mouse cursor
    if gui
        k = [(l, i) for l in eachindex(lv) for i in eachindex(ids[l])]
        _hover_points!(
            ax,
            [l + off[ids[l][i]] for (l, i) in k],
            [vals[l][i] for (l, i) in k],
            ["$(ids[l][i])\n$(_hover_value(vals[l][i], _label_units(yl)))" for (l, i) in k],
        )
    end

    return fig
end

"""
    plot(study, :covariate, kind; <keyword arguments>)

Plot subject-level values of a study measure (see `study_values()`) against a numeric covariate of the design table (e.g. age): one point per subject, colored by the levels of a design column (e.g. group), with the least-squares regression line of all plotted subjects and its Pearson correlation.

The recordings of one subject are averaged first; a covariate that differs between the sessions of a subject is averaged.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `kind::Symbol`: measure (`:avg`, `:psd`, `:tf`, `:itpc`, `:erds` or the name of an `:fc` or `:cor` measure)
- `covariate::Symbol`: numeric column of the design table
$(_STUDY_VALUES_DOC)
- `condition::Union{Nothing, String}=nothing`: condition; may be omitted if the measure has one condition
- `group::Union{Nothing, String}=nothing`: subjects of one group; `nothing`: all subjects
- `by::Union{Nothing, Symbol}=:group`: design column whose levels color the points; `nothing`: one color
- `fit::Bool=true`: if `true`, draw the regression line (with its 95% confidence band) and the Pearson correlation (r, p) in the legend
- `xlabel::String="default"`: x-axis label
- `ylabel::String="default"`: y-axis label
- `title::String="default"`: plot title
- `leg::Bool=true`: if `true`, draw a legend (outside the plot, on the right)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: subject, its covariate and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_values()`, `plot(study, :values)`, `study_stats()`

# Examples

```julia
plot(study, :covariate, :avg; covariate = :age, ch = "Pz", tlim = (0.3, 0.5),
    condition = "target")
```
"""
function plot(
    study::NA.STUDY, ::Val{:covariate}, kind::Symbol; kwargs...,
)::GLMakie.Figure
    return _plot_study_covariate(study, kind; kwargs...)
end

function _plot_study_covariate(
    study::NA.STUDY,
    kind::Symbol;
    covariate::Symbol,
    ch::Union{Nothing, String, Vector{String}} = nothing,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    stats::Union{Nothing, NamedTuple} = nothing,
    cluster::Union{Nothing, Int64} = nothing,
    db::Bool = true,
    condition::Union{Nothing, String} = nothing,
    group::Union{Nothing, String} = nothing,
    by::Union{Nothing, Symbol} = :group,
    fit::Bool = true,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    kind = _study_kind(kind)
    m = _study_measure(study, kind)
    if isnothing(condition)
        length(m.conditions) == 1 || throw(
            ArgumentError(
                "condition must be given (conditions: $(join(repr.(m.conditions), ", "))).",
            ),
        )
        condition = m.conditions[1]
    end
    covariate in (:subject, :session, :group, :file, :include) &&
        throw(ArgumentError("covariate must be a covariate of the design table."))
    covariate in propertynames(study.design) ||
        throw(ArgumentError("Design table has no column $covariate."))
    eltype(study.design[!, covariate]) <: Union{Missing, Real} ||
        throw(ArgumentError("Covariate $covariate must be numeric."))
    isnothing(by) || by in propertynames(study.design) ||
        throw(ArgumentError("Design table has no column $by."))
    v = _study_values(study, kind; ch, tlim, flim, stats, cluster, condition, db,
        sessions = false)
    df = v.df
    isnothing(group) || (df = df[df.group .== group, :])
    df = df[.!ismissing.(df[!, covariate]), :]
    isnothing(by) || (df = df[.!ismissing.(df[!, by]), :])
    df = df[isfinite.(Float64.(df[!, covariate])), :]
    DataFrames.nrow(df) > 0 ||
        throw(ArgumentError("No subjects with values of $covariate."))
    x = Float64.(df[!, covariate])
    y = df.value
    lv = isnothing(by) ? ["all"] : unique(string.(df[!, by]))
    col = isnothing(by) ? fill("all", length(y)) : string.(df[!, by])

    # prepare plot
    GLMakie.activate!(; title = "plot(): study, covariate")
    fig = GLMakie.Figure(; size = (800, 500))
    kn = _study_kind_name(v.kind, v.m)
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title,
        string(covariate), _study_values_label(v.kind, v.unit, v.db, v.m),
        "$kn, $(v.desc), condition $condition, vs $covariate",
    )
    ax = GLMakie.Axis(fig[1, 1]; xlabel = xl, ylabel = yl, title = tt, _AXIS_LOCK_KWARGS...)
    _style_axis!(ax)
    colors =
        isnothing(by) ? [mono ? :black : _group_colors(1)[1]] :
        _group_colors(length(lv); mono = mono)

    # regression line and its 95% confidence band
    n = length(x)
    labelled = !isnothing(by)
    if fit
        if n >= 3 && std(x) > 0
            b = cov(x, y) / var(x)
            a = mean(y) - b * mean(x)
            r = cor(x, y)
            res = y .- (a .+ b .* x)
            s = sqrt(sum(abs2, res) / (n - 2))
            xs = collect(range(extrema(x)...; length = 100))
            h =
                quantile(TDist(n - 2), 0.975) .* s .*
                sqrt.(1 / n .+ (xs .- mean(x)) .^ 2 ./ sum(abs2, x .- mean(x)))
            yf = a .+ b .* xs
            tv = abs(r) < 1 ? r * sqrt((n - 2) / (1 - r^2)) : sign(r) * Inf
            p = 2 * ccdf(TDist(n - 2), abs(tv))
            pstr = p < 0.001 ? "p < 0.001" : "p = $(round(p; digits = 3))"
            GLMakie.band!(ax, xs, yf .- h, yf .+ h; color = (:gray, 0.2))
            GLMakie.lines!(ax, xs, yf; color = :black, linewidth = 2,
                label = "r = $(round(r; digits = 2)), $pstr (n = $n)")
            labelled = true
        else
            _info(
                "Fewer than 3 subjects or a constant covariate: regression line is not drawn.",
            )
        end
    end
    for (l, name) in enumerate(lv)
        sel = col .== name
        # drawn above the confidence band (transparent plots are drawn last in GLMakie)
        GLMakie.translate!(
            GLMakie.scatter!(ax, x[sel], y[sel]; color = colors[l], markersize = 10,
                strokecolor = :black, strokewidth = 0.5,
                label = isnothing(by) ? nothing : "$name (n = $(count(sel)))"),
            0, 0, 20,
        )
    end

    leg && labelled && _side_legend!(fig, ax)

    # subject, covariate and value under the mouse cursor
    gui && _hover_points!(
        ax, x, y,
        [
            "$(df.subject[i])\n$covariate: $(_hover_value(x[i], ""))\n" *
            _hover_value(y[i], _label_units(yl)) for i in eachindex(x)
        ],
    )

    return fig
end

"""
    plot(study, :overview; <keyword arguments>)

Plot an overview of the study recordings (see `study_overview()`):

- left: data availability and the number of epochs (without the rejected ones) of each subject (rows) in each session and condition (columns); `–`: no recording, red numbers: no epochs of the condition, gray cells: recordings excluded from the analyses
- right: bad channels of each recording (rows) (`all_channels = false`: only the channels bad in at least one recording)

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `all::Bool=true`: if `true`, include the recordings excluded from the analyses
- `all_channels::Bool=false`: if `true`, plot all channels in the bad channels panel
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: subject, condition and number of epochs under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_overview()`, `study_check()`
"""
function plot(study::NA.STUDY, ::Val{:overview}; kwargs...)::GLMakie.Figure
    return _plot_study_overview(study; kwargs...)
end

function _plot_study_overview(
    study::NA.STUDY;
    all::Bool = true,
    all_channels::Bool = false,
    title::String = "default",
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    tt =
        title == "default" ?
        (isempty(study.name) ? "Study overview" : "Study $(study.name)") :
        title
    return plot_study_overview(
        study_overview(study; all); all_channels, title = tt, mono, gui,
    )
end

"""
    plot_study_overview(ov; <keyword arguments>)

Plot a result of `study_overview()`, as `plot(study, :overview)`.

# Arguments

- `ov::NamedTuple`: result of `study_overview()`
- `all_channels::Bool=false`: if `true`, plot all channels in the bad channels panel
- `title::String="default"`: plot title
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: subject, condition and number of epochs under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`study_overview()`, `plot(study, :overview)`
"""
function plot_study_overview(
    ov::NamedTuple;
    all_channels::Bool = false,
    title::String = "default",
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    Base.all(k -> haskey(ov, k), (:recordings, :epochs, :conditions, :bad, :labels)) ||
        throw(ArgumentError("ov must be a result of study_overview()."))
    r = ov.recordings
    e = ov.epochs
    subj = unique(r.subject)
    ses = unique(r.session)
    cs = ov.conditions
    multi_ses = length(ses) > 1
    cname(c) = isempty(c) ? "(none)" : c

    # epochs: subject × (session, condition); NaN: no recording
    cols = [(s, c) for s in ses for c in cs]
    N = fill(NaN, length(subj), length(cols))
    X = falses(length(subj), length(cols))
    for x in eachrow(e)
        i = findfirst(==(x.subject), subj)
        j = findfirst(==((x.session, x.condition)), cols)
        N[i, j] = x.n_epochs
        X[i, j] = !x.include
    end
    # recordings that could not be loaded: no data
    for x in eachrow(r)
        x.ok && continue
        i = findfirst(==(x.subject), subj)
        for (j, (s, _)) in enumerate(cols)
            s == x.session && (N[i, j] = NaN)
        end
    end
    col_lbl = [
        multi_ses ? (length(cs) == 1 ? "ses $s" : "ses $s\n$(cname(c))") : cname(c)
        for (s, c) in cols
    ]

    # bad channels: recording × channel
    rec_lbl = multi_ses ? r.subject .* "/" .* r.session : copy(r.subject)
    bi = all_channels ? collect(eachindex(ov.labels)) : findall(vec(any(ov.bad; dims = 1)))
    B = Float64.(ov.bad[:, bi])

    GLMakie.activate!(; title = "plot(): study, overview")
    nr = max(length(subj), length(rec_lbl))
    w = clamp(450 + 70 * length(cols) + 22 * max(length(bi), 8), 900, 1800)
    h = clamp(170 + 22 * nr, 400, 1400)
    fig = GLMakie.Figure(; size = (w, h))
    tt = title == "default" ? "Study overview" : title
    fs = nr > 40 ? 7 : 10

    # availability and epochs
    ax1 = GLMakie.Axis(
        fig[1, 1];
        title = "Epochs (subject × " * (multi_ses ? "session × condition)" : "condition)"),
        xticks = (collect(eachindex(cols)), col_lbl),
        yticks = (collect(eachindex(subj)), subj),
        yreversed = true,
        xticklabelsize = fs,
        yticklabelsize = fs,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax1)
    ax1.xgridvisible = false
    ax1.ygridvisible = false
    mx = Base.all(isnan, N) ? 1.0 : max(1.0, maximum(Base.filter(!isnan, N)))
    hm = GLMakie.heatmap!(
        ax1, 1:length(cols), 1:length(subj), permutedims(N);
        colormap = mono ? GLMakie.Reverse(:grays) : :Blues,
        colorrange = (0, mx),
        nan_color = :white,
    )
    any(X) && GLMakie.heatmap!(
        ax1, 1:length(cols), 1:length(subj), permutedims(ifelse.(X, 1.0, NaN));
        colormap = [(:gray, 0.6), (:gray, 0.6)], nan_color = :transparent,
    )
    if length(N) <= 2000
        for i in axes(N, 1), j in axes(N, 2)
            v = N[i, j]
            txt = isnan(v) ? "–" : string(Int64(v))
            c =
                isnan(v) ? :gray40 :
                v == 0 ? (mono ? :black : :red) :
                v > 0.6 * mx ? :white : :black
            GLMakie.text!(ax1, j, i; text = txt, align = (:center, :center), fontsize = fs,
                color = c, font = v == 0 ? :bold : :regular)
        end
    end
    # whole numbers of epochs: number of ticks dividing the range
    n_cb = something(findfirst(k -> isinteger(mx / (k - 1)), 5:-1:2), 4)
    _colorbar!(fig[1, 2], hm; ax = ax1, n = (5:-1:2)[n_cb], label = "Epochs", width = 12)

    # bad channels
    ax2 = GLMakie.Axis(
        fig[1, 3];
        title = "Bad channels" *
                (all_channels ? "" : " ($(length(bi))/$(length(ov.labels)))"),
        xticks = (collect(eachindex(bi)), ov.labels[bi]),
        yticks = (collect(eachindex(rec_lbl)), rec_lbl .* " (" .* string.(r.n_bad) .* ")"),
        yreversed = true,
        xticklabelrotation = pi / 2,
        xticklabelsize = fs,
        yticklabelsize = fs,
        _AXIS_LOCK_KWARGS...,
    )
    _style_axis!(ax2)
    ax2.xgridvisible = false
    ax2.ygridvisible = false
    if isempty(bi)
        GLMakie.text!(ax2, 0.5, 0.5; text = "no bad channels", space = :relative,
            align = (:center, :center))
        GLMakie.hidexdecorations!(ax2)
    else
        GLMakie.heatmap!(
            ax2, 1:length(bi), 1:length(rec_lbl), permutedims(B);
            colormap = [:white, mono ? :black : :red], colorrange = (0, 1),
        )
        ex = .!r.include
        any(ex) && GLMakie.heatmap!(
            ax2, 1:length(bi), 1:length(rec_lbl),
            permutedims(repeat(ifelse.(ex, 1.0, NaN), 1, length(bi)));
            colormap = [(:gray, 0.4), (:gray, 0.4)], nan_color = :transparent,
        )
    end
    GLMakie.colsize!(fig.layout, 1, GLMakie.Auto(max(length(cols), 2)))
    GLMakie.colsize!(fig.layout, 3, GLMakie.Auto(max(length(bi), 8) / 3))

    GLMakie.Label(fig[0, :], tt; fontsize = 16, font = :bold, tellwidth = false)

    gui && _hover_readout!(
        ax1, string.(subj), "epochs"; xlabels = replace.(col_lbl, "\n" => ", "),
    )

    return fig
end

# the statistic of a result of study_stats() is t (otherwise F)
_study_stats_t(st::NamedTuple)::Bool =
    st.test in (
        :ttest, :ttest_welch, :ttest_paired, :ttest_mixed, :ttest_factorial, :ttest_ancova,
        :ttest_contrast,
        :ttest_lmm, :regression,
    )

# compared levels or tested effect of a result of study_stats()
function _study_stats_label(st::NamedTuple)::String
    ws = get(st, :weights, (;))
    # (contrast of the levels: with their weights)
    lvs(l, f) =
        haskey(ws, f) ?
        "contrast " *
        join(["$(v) ($(round(w; digits = 2)))" for (v, w) in zip(l, ws[f])], ", ") :
        length(l) == 2 ? "$(l[1]) vs $(l[2])" : join(l, ", ")
    # levels of the other factors
    at = get(st, :at, (;))
    sf = isempty(at) ? "" : " (" * join(["$f: $v" for (f, v) in pairs(at)], ", ") * ")"
    # covariates: in the effect or adjusted for
    covs = get(st, :covariates, Symbol[])
    eff = st.effect isa Vector{Symbol} ? st.effect : [st.effect]
    adj = Base.filter(!in(eff), covs)
    isempty(adj) || (sf = " (adjusted for $(join(adj, ", ")))" * sf)
    # name of the contrast of study_contrasts()
    haskey(st, :contrast) && !any(in(covs), eff) && return st.contrast * sf
    any(in(covs), eff) && return join(eff, " × ") * sf
    st.factor isa Symbol && return lvs(st.levels, st.factor) * sf
    st.effect === :interaction && return join(st.factor, " × ") * sf
    st.effect isa Vector{Symbol} && return join(st.effect, " × ") * sf
    i = findfirst(==(st.effect), st.factor)
    return "$(st.effect): $(lvs(st.levels[i], st.effect))" * sf
end

"""
    plot(study, :avg_measures; <keyword arguments>)

Plot the measurement window and the measured points on the averaged responses (ERP, ERF) of the subjects of a study, to check the measures of `study_avg_measures()` and `study_avg_stats()` before they are used: one small plot for each subject, with the waveforms of the conditions. The arguments of the measures (`t`, `peak`, `neighbors`, `frac_peak`, `frac_area`) are those of `avg_measures()`. Requires the `:avg` measure (see `study_measure!()`).

A peak at the first or the last sample of the window is drawn as an open circle and noted above the plot, as are the measures that were not found.

# Arguments

- `study::NeuroAnalyzer.STUDY`
- `ch::Union{String, Vector{String}}`: channel, or channels averaged as a region of interest
- `t::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: time window or time point (the nearest sample) in seconds; `nothing`: the whole epoch
- `peak::Symbol=:abs`, `neighbors::Int64=0`, `frac_peak::Real=0.5`, `frac_area::Real=0.5`: peak, local peak and fractional latencies, see `avg_measures()`
- `measures::Union{Symbol, Vector{Symbol}}=[:peak, :t_onset, :t_offset, :t_area]`: drawn measures, see `plot_avg_measures()`
- `condition::Union{Nothing, String, Vector{String}}=nothing`: condition(s); `nothing`: all conditions of the measure
- `group::Union{Nothing, String}=nothing`: subjects of one group; `nothing`: all subjects
- `sessions::Bool=false`: if `true`, one plot per recording (session) instead of per subject
- `jackknife::Bool=false`: if `true`, the leave-one-out grand averages (of the subjects of the same group, without the subject in the title) that are measured with `jackknife = true` in `study_avg_measures()`; the points are the measures of these averages, not the values of the subjects calculated from them
- `xlabel::String="default"`: x-axis label; `"default"` uses "Time [s]"
- `ylabel::String="default"`: y-axis label; `"default"` uses "Amplitude [units]"
- `title::String="default"`: plot title
- `ylink::Bool=true`: if `true`, all plots have the same y-axis
- `yrev::Bool=false`: if `true`, reverse the y-axis
- `leg::Bool=true`: if `true`, draw the legend
- `mono::Bool=false`: if `true`, use a monochrome palette
- `gui::Bool=true`: if `true`, the plot is interactive: condition, time and amplitude of the measured point under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# Notes

Subjects without data of the channel (bad channel) are left out. At most 100 plots are drawn: select a group.

# See also

`study_avg_measures()`, `study_avg_stats()`, `plot_avg_measures()`, `plot(study, :avg)`

# Examples

```julia
study_measure!(study, :avg; ch = "eeg", bl = (-0.2, 0))
w = (t = (0.25, 0.6), peak = :pos)
plot(study, :avg_measures; ch = "Pz", w...)
m = study_avg_measures(study; ch = "Pz", w...)
```
"""
function plot(study::NA.STUDY, ::Val{:avg_measures}; kwargs...)::GLMakie.Figure
    return _plot_study_avg_measures(study; kwargs...)
end

function _plot_study_avg_measures(
    study::NA.STUDY;
    ch::Union{String, Vector{String}},
    t::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    peak::Symbol = :abs,
    neighbors::Int64 = 0,
    frac_peak::Real = 0.5,
    frac_area::Real = 0.5,
    measures::Union{Symbol, Vector{Symbol}} = [:peak, :t_onset, :t_offset, :t_area],
    condition::Union{Nothing, String, Vector{String}} = nothing,
    group::Union{Nothing, String} = nothing,
    sessions::Bool = false,
    jackknife::Bool = false,
    xlabel::String = "default",
    ylabel::String = "default",
    title::String = "default",
    ylink::Bool = true,
    yrev::Bool = false,
    leg::Bool = true,
    mono::Bool = false,
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    m = _study_measure(study, :avg)
    d, idx = _study_measure_rows(study, m)
    chs, chi = _study_avg_ch(m, ch, true)
    ci = _study_conditions(m, condition)
    w = _avg_window(
        m.t, something(t, (m.t[1], m.t[end])); peak, neighbors, frac_peak, frac_area,
    )
    sessions && jackknife &&
        throw(ArgumentError("jackknife is not used with sessions."))
    isnothing(group) || group in d.group ||
        throw(ArgumentError("Group $(repr(group)) is not in the study."))

    # name and group of each subject (or recording)
    first_row =
        sessions ? collect(1:DataFrames.nrow(d)) :
        unique(i -> d.subject[i], eachindex(d.subject))
    names_s =
        sessions ? d.subject .* ", session " .* d.session : d.subject[first_row]
    grp = [
        _study_subject_value(d.group[sessions ? [r] : d.subject .== d.subject[r]]) for
        r in first_row
    ]

    # subject × condition × time
    Y = cat(
        [_study_avg_waves(m, d, idx, c, chi; roi = true, sessions) for c in ci]...;
        dims = 2,
    )
    if jackknife
        J = fill(NaN, size(Y))
        for c in axes(Y, 2), g in unique(grp)
            s = [
                i for i in axes(Y, 1) if
                isequal(grp[i], g) && !any(isnan, @view(Y[i, c, :]))
            ]
            length(s) >= 2 || continue
            for i in s
                J[i, c, :] = mean(Y[setdiff(s, i), c, :]; dims = 1)
            end
        end
        Y = J
    end
    sel = [
        i for i in axes(Y, 1) if (isnothing(group) || isequal(grp[i], group)) &&
            any(c -> !any(isnan, @view(Y[i, c, :])), axes(Y, 2))
    ]
    isempty(sel) && throw(ArgumentError("No data of the selected channels."))

    units = m.unit[chi[1]]
    ch_str = length(chs) == 1 ? chs[1] : "mean of $(length(chs)) channels"
    xl, yl, tt = _set_defaults(
        xlabel, ylabel, title, "Time [s]", "Amplitude [$units]",
        (jackknife ? "Leave-one-out averages, " : "Averages of the subjects, ") * ch_str,
    )
    GLMakie.activate!(; title = "plot(): study, avg_measures")
    return _plot_wave_measures(
        m.t, [Y[i, :, :] for i in sel], w;
        titles = (jackknife ? "without " : "") .* names_s[sel], labels = m.conditions[ci],
        measures = vcat(measures), units, xlabel = xl, ylabel = yl, title = tt,
        ylink, yrev, leg, mono, gui,
    )
end
