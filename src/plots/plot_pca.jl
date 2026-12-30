export plot_pca
export plot_scree

"""
    plot_pca(df, vars; <keyword arguments>)

Plot a PCA biplot (PC1 vs PC2 scores with loading vectors).

Requires at least 2 PCs; returns `nothing` with a warning otherwise.

# Arguments

- `df::DataFrame`: input data
- `vars::Union{Vector{String}, Vector{Symbol}}`: variable names for PCA
- `n::Int64=length(vars)`: number of PCs to compute (≥ 2 needed for the plot)
- `zstd::Bool=true`: if `true`, Z-score standardise before PCA

# Returns

- `GLMakie.Figure`: biplot figure, or `nothing` if fewer than 2 PCs result

# See also

`plot_scree()`, `pca_decompose()`
"""
function plot_pca(
    df::DataFrame,
    vars::Union{Vector{String}, Vector{Symbol}};
    n::Int64 = length(vars),
    zstd::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    pca = pcacomp(df, vars; n = n, zstd = zstd)
    n_pc = length(pca.pc_model.prinvars)

    if n_pc < 2
        _warn("Could not compute ≥ 2 PCs; plot not generated.")
        return nothing
    end

    # loadings scaled by 2 for visibility (Z-scored variables)
    return _plot_biplot(
        pca.pc[:, "PC1"], pca.pc[:, "PC2"], pca.pcp[:, 1:2], string.(vars);
        pcv = (pca.pcv[1], pca.pcv[2]),
        scale = 2,
    )
end

"""
    plot_scree(df, vars; <keyword arguments>)

Plot a PCA scree plot showing variance explained and eigenvalues per PC.

# Arguments

- `df::DataFrame`: input data
- `vars::Union{Vector{String}, Vector{Symbol}}`: variable names for PCA
- `n::Int64=length(vars)`: number of PCs to compute
- `zstd::Bool=true`: if `true`, Z-score standardize before PCA

# Returns

- `GLMakie.Figure`: two-panel figure (% variance explained + eigenvalues)

# See also

`plot_pca()`, `pca_decompose()`
"""
function plot_scree(
    df::DataFrame,
    vars::Union{Vector{String}, Vector{Symbol}};
    n::Int64 = length(vars),
    zstd::Bool = true,
)::GLMakie.Figure
    pca = pcacomp(df, vars; n = n, zstd = zstd)
    return _plot_scree(pca.pcv, pca.pc_model.prinvars; kaiser = true)
end

"""
    _plot_biplot(x, y, load, vlabels; <keyword arguments>)

PCA biplot: scores on PC1 (`x`) and PC2 (`y`) with a loading vector per variable (rows of `load`: loadings on PC1 and PC2, multiplied by `scale`); up to 10 variables are named in a legend, more at the tips of their vectors.
"""
function _plot_biplot(
    x::AbstractVector,
    y::AbstractVector,
    load::AbstractMatrix,
    vlabels::Vector{String};
    pcv::Tuple{Real, Real},
    scale::Real,
    title::String = "Biplot",
)::GLMakie.Figure
    GLMakie.activate!(; title = "plot_pca()")
    fig = GLMakie.Figure()
    ax = GLMakie.Axis(
        fig[1, 1];
        aspect = 1,
        title = title,
        xlabel = "PC1 ($(round(pcv[1], digits = 1))%)",
        ylabel = "PC2 ($(round(pcv[2], digits = 1))%)",
    )
    GLMakie.scatter!(ax, x, y; markersize = length(x) > 1000 ? 3 : 10)

    # one loading vector per variable: (loading on PC1, loading on PC2)
    n_var = size(load, 1)
    cmap = GLMakie.resample_cmap(:darktest, max(2, n_var))
    for idx = 1:n_var
        GLMakie.arrows2d!(
            ax,
            (0, 0),
            (load[idx, 1] * scale, load[idx, 2] * scale);
            color = cmap[idx],
            label = vlabels[idx],
        )
        n_var > 10 && GLMakie.text!(
            ax, load[idx, 1] * scale, load[idx, 2] * scale;
            text = vlabels[idx], fontsize = 10, color = cmap[idx],
        )
    end
    n_var <= 10 && axislegend(ax; position = :rt)

    return fig
end

"""
    _plot_scree(pcv, eig; <keyword arguments>)

PCA scree plot: variance explained by each PC (`pcv`, %) and the eigenvalues (`eig`); with `kaiser = true` the Kaiser criterion (eigenvalue 1, for standardized variables) is marked.
"""
function _plot_scree(
    pcv::AbstractVector,
    eig::AbstractVector;
    kaiser::Bool = false,
    title::String = "Scree plot",
)::GLMakie.Figure
    n_pc = length(eig)
    xl = ["PC$i" for i = 1:n_pc]

    GLMakie.activate!(; title = "plot_scree()")
    fig = GLMakie.Figure()
    ax1 = GLMakie.Axis(
        fig[1, 1];
        title = title,
        xticks = (1:n_pc, xl),
        ylabel = "% variance explained",
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
    )
    GLMakie.xlims!(ax1, (0.5, n_pc + 0.5))
    GLMakie.ylims!(ax1, (0, 100))

    cmap = GLMakie.resample_cmap(:darktest, max(2, n_pc))
    for idx = 1:n_pc
        GLMakie.barplot!(ax1, idx, pcv[idx]; color = cmap[idx])
    end

    ax2 = GLMakie.Axis(
        fig[2, 1];
        xticks = (1:n_pc, xl),
        ylabel = "Eigenvalues",
    )
    GLMakie.xlims!(ax2, (0.5, n_pc + 0.5))
    GLMakie.ylims!(ax2, (0, ceil(maximum(eig); digits = 0)))
    GLMakie.lines!(ax2, 1:n_pc, eig; color = :black)
    GLMakie.scatter!(ax2, 1:n_pc, eig; markersize = 10, color = :black)
    kaiser && GLMakie.hlines!(ax2, 1; linestyle = :dash, color = :black)

    return fig
end

# PCA of the channels of a NEURO object (one model for all epochs, `pca_decompose()`)
function _plot_obj_pca(
    obj::NA.NEURO,
    ch::Union{String, Vector{String}, Regex},
    n::Union{Nothing, Int64},
    exclude_bad_channels::Bool,
)
    chi = _plot_obj_ch(obj, ch; exclude_bad_channels = exclude_bad_channels, min_n = 2)
    n = isnothing(n) ? length(chi) : n
    r = pca_decompose(obj; ch = labels(obj)[chi], n = n, exclude_bad_channels = false)
    m = r.pc_model
    return (
        r = r,
        clabels = labels(obj)[chi],
        # % of the total variance and eigenvalues of the PCs; loadings: channels × PCs
        pcv = 100 .* MultivariateStats.principalvars(m) ./ MultivariateStats.var(m),
        eig = MultivariateStats.principalvars(m),
        load = MultivariateStats.projection(m),
    )
end

"""
    plot_pca(obj; <keyword arguments>)

Calculate PCA of the channels of a NEURO object (`pca_decompose()`, one model for all epochs) and plot a biplot: PC1 vs PC2 scores of the samples of a time segment or an epoch, with the loading vector of each channel.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel names (≥ 2 channels)
- `n::Union{Nothing, Int64}=nothing`: number of PCs to calculate (default: number of channels)
- `seg::Tuple{Real, Real}=(0, 10)`: time segment (continuous object) in seconds
- `ep::Int64=0`: epoch (epoched object)
- `title::String="default"`: plot title
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_scree()`, `pca_decompose()`

# Examples

```julia
plot_pca(eeg; ch = "eeg", seg = (0, 10))
```
"""
function plot_pca(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    n::Union{Nothing, Int64} = nothing,
    seg::Tuple{Real, Real} = (0, 10),
    ep::Int64 = 0,
    title::String = "default",
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::GLMakie.Figure
    isnothing(n) || n >= 2 || throw(ArgumentError("n must be ≥ 2."))
    p = _plot_obj_pca(obj, ch, n, exclude_bad_channels)
    size(p.r.pc, 1) >= 2 || throw(ArgumentError("Fewer than 2 PCs were calculated."))
    # scores of the segment (continuous object) or the epoch
    sel = _plot_obj_signal(obj, 1; seg = seg, ep = ep)
    if nepochs(obj) == 1
        s1, s2, epi = vsearch(sel.t[1], obj.time_pts), vsearch(sel.t[end], obj.time_pts), 1
    else
        s1, s2, epi = 1, epoch_len(obj), ep
    end
    x = p.r.pc[1, s1:s2, epi]
    y = p.r.pc[2, s1:s2, epi]
    # loading vectors (unit length) scaled to the range of the scores
    sc = 0.8 * maximum(abs, vcat(x, y)) / maximum(hypot.(p.load[:, 1], p.load[:, 2]))
    return _plot_biplot(
        x, y, p.load[:, 1:2], p.clabels;
        pcv = (p.pcv[1], p.pcv[2]),
        scale = sc,
        title = _plot_obj_dflt(title, "Biplot" * sel.suffix),
    )
end

"""
    plot_scree(obj; <keyword arguments>)

Calculate PCA of the channels of a NEURO object (`pca_decompose()`, one model for all epochs) and plot the variance explained by each PC (% of the total variance) and the eigenvalues.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel names (≥ 2 channels)
- `n::Union{Nothing, Int64}=nothing`: number of PCs to calculate (default: number of channels)
- `title::String="Scree plot"`: plot title
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_pca()`, `pca_decompose()`
"""
function plot_scree(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    n::Union{Nothing, Int64} = nothing,
    title::String = "Scree plot",
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::GLMakie.Figure
    p = _plot_obj_pca(obj, ch, n, exclude_bad_channels)
    return _plot_scree(p.pcv, p.eig; title = title)
end
