# plots of the head model (BEM), source space (SOURCESPACE) and noise covariance (NOISECOV)

# names of the surfaces of a BEM model (innermost first), with their conductivities
function _bem_names(bem::NA.BEM)::Vector{String}
    n = length(bem.surfaces)
    l = [
        replace(get(s.header, :surface, "surface $i"), "_" => " ") for
        (i, s) in enumerate(bem.surfaces)
    ]
    return ["$(l[i]) ($(bem.conductivity[i]) S/m)" for i = 1:n]
end

"""
    plot(bem; <keyword arguments>)

Plot the surfaces of a boundary element model of the head: nested semi-transparent surfaces, e.g. to check if they cross or are shifted.

With `gui = true` the plot is shown in an interactive window, with the mouse and the keys of `plot(srf)`.

# Arguments

- `bem::NeuroAnalyzer.BEM`: head model (`import_bem()`)
- `surfaces::AbstractVector{<:Integer}=eachindex(bem.surfaces)`: surfaces to plot (1: the innermost one)
- `alpha::Real=0.3`: opacity of the surfaces (0.0-1.0)
- `leg::Bool=true`: if `true`, draw a legend: names and conductivities of the surfaces
- `axes::Bool=false`: show axes (coordinates in mm)
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees
- `title::String=""`: plot title
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot(srf)`, `plot(src)`, `import_bem()`, `bem_repair()`

# Examples

```julia
plot(import_bem("sample-5120-bem.fif"); gui = false)
```
"""
function plot(bem::NA.BEM; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_bem(bem; kwargs...)
end

function _plot_bem(
    bem::NA.BEM;
    surfaces::AbstractVector{<:Integer} = eachindex(bem.surfaces),
    alpha::Real = 0.3,
    leg::Bool = true,
    axes::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    title::String = "",
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _in(alpha, (0.0, 1.0), "alpha")
    isempty(surfaces) && throw(ArgumentError("surfaces must not be empty."))
    for i in surfaces
        _in(i, (1, length(bem.surfaces)), "surfaces")
    end

    fig, ax = _surface_axis("plot(): head model"; title, axes, cam)
    names = _bem_names(bem)
    for i in sort(unique(surfaces))
        s = bem.surfaces[i]
        GLMakie.mesh!(
            ax, s.vertices, s.faces;
            color = _GROUP_PALETTE[mod1(i, _MAX_GROUPS)],
            alpha = alpha,
            transparency = alpha < 1,
            label = names[i],
        )
    end
    leg && GLMakie.Legend(
        fig[2, 1],
        [
            GLMakie.PolyElement(; color = (_GROUP_PALETTE[mod1(i, _MAX_GROUPS)], 0.6))
            for
            i in sort(unique(surfaces))
        ],
        names[sort(unique(surfaces))];
        orientation = :horizontal,
        framevisible = false,
    )
    _view_keys!(fig, ax)
    gui && _show_maximized(fig)
    return gui ? nothing : fig
end

"""
    plot(src; <keyword arguments>)

Plot the positions of the sources of a source space: points, and the surface between the sources of cortical spaces.

With `gui = true` the plot is shown in an interactive window, with the mouse and the keys of `plot(srf)`.

# Arguments

- `src::NeuroAnalyzer.SOURCESPACE`: source space (`source_space()`, `import_src()`)
- `normals::Bool=false`: if `true`, draw the directions of the normals of the sources
- `markersize::Real=1.5`: size of the points in mm
- `alpha::Real=0.5`: opacity of the surfaces (0.0-1.0); 0: points only
- `leg::Bool=true`: if `true`, draw a legend: names of the spaces and numbers of their sources
- `axes::Bool=false`: show axes (coordinates in mm)
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees
- `title::String=""`: plot title
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot(srf)`, `plot(bem)`, `plot(stc, srf)`, `import_src()`

# Examples

```julia
plot(import_src("sample-oct-6-src.fif"); gui = false)
```
"""
function plot(src::NA.SOURCESPACE; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_src(src; kwargs...)
end

function _plot_src(
    src::NA.SOURCESPACE;
    normals::Bool = false,
    markersize::Real = 1.5,
    alpha::Real = 0.5,
    leg::Bool = true,
    axes::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    title::String = "",
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _in(alpha, (0.0, 1.0), "alpha")
    markersize > 0 || throw(ArgumentError("markersize must be > 0."))

    fig, ax = _surface_axis("plot(): source space"; title, axes, cam)
    cols = [_GROUP_PALETTE[mod1(i, _MAX_GROUPS)] for i in eachindex(src.spaces)]
    n = [count(==(i), src.space) for i in eachindex(src.spaces)]
    for i in eachindex(src.spaces)
        p = src.pos[src.space .== i, :]
        size(src.triangles[i], 1) > 0 && alpha > 0 &&
            GLMakie.mesh!(
                ax, p, src.triangles[i];
                color = cols[i], alpha = alpha, transparency = alpha < 1,
            )
        pts = GLMakie.Point3f.(eachrow(p))
        GLMakie.meshscatter!(ax, pts; markersize = markersize, color = cols[i])
        normals && GLMakie.arrows3d!(
            ax, pts, GLMakie.Vec3f.(eachrow(src.normals[src.space .== i, :] .* 6));
            color = cols[i], shaftradius = 0.15, tipradius = 0.4, tiplength = 1.5,
        )
    end
    leg && GLMakie.Legend(
        fig[2, 1],
        [GLMakie.PolyElement(; color = c) for c in cols],
        ["$(src.spaces[i]) ($(n[i]) sources)" for i in eachindex(src.spaces)];
        orientation = :horizontal,
        framevisible = false,
    )
    _view_keys!(fig, ax)
    gui && _show_maximized(fig)
    return gui ? nothing : fig
end

"""
    plot(cov; <keyword arguments>)

Plot a noise covariance: one map for each channel type (the types have different units).

# Arguments

- `cov::NeuroAnalyzer.NOISECOV`: noise covariance (`noise_cov()`, `import_cov()`)
- `type::Symbol=:cov`: `:cov` (covariance) or `:cor` (correlation: the covariance divided by the standard deviations of both channels)
- `ch::Union{Nothing, Vector{String}}=nothing`: channels; `nothing`: all channels
- `cmap::Symbol=:bluesreds`: color map; its range is symmetric around 0 (`type = :cor`: -1 to 1)
- `mono::Bool=false`: if `true`, use a monochrome palette
- `title::String="default"`: plot title
- `gui::Bool=true`: if `true`, the plot is interactive: channels and value under the mouse cursor

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`noise_cov()`, `import_cov()`, `whitener()`, `plot_matrix()`

# Examples

```julia
plot(noise_cov(eeg; ch = "eeg"); type = :cor, gui = false)
```
"""
function plot(cov::NA.NOISECOV; kwargs...)::GLMakie.Figure
    return _plot_noise_cov(cov; kwargs...)
end

function _plot_noise_cov(
    cov::NA.NOISECOV;
    type::Symbol = :cov,
    ch::Union{Nothing, Vector{String}} = nothing,
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    title::String = "default",
    gui::Bool = true,
)::GLMakie.Figure
    # validate
    _check_var(type, [:cov, :cor], "type")
    idx = if isnothing(ch)
        collect(eachindex(cov.labels))
    else
        isempty(ch) && throw(ArgumentError("No channels selected."))
        d = setdiff(ch, cov.labels)
        isempty(d) ||
            throw(ArgumentError("Channels not in the covariance: $(join(d, ", "))."))
        [findfirst(==(l), cov.labels) for l in ch]
    end

    pal = _palette(cmap; mono = mono)
    types = unique(cov.channel_type[idx])
    GLMakie.activate!(; title = "plot(): noise covariance")
    fig = GLMakie.Figure(; size = (750 * length(types), 700))
    for (k, t) in enumerate(types)
        i = Base.filter(j -> cov.channel_type[j] == t, idx)
        m = cov.cov[i, i]
        if type === :cor
            s = sqrt.(LinearAlgebra.diag(m))
            # (channels without noise, e.g. flat ones: no correlation)
            m = m ./ (s * s')
        end
        v = Base.filter(isfinite, vec(m))
        r = type === :cor ? 1.0 : isempty(v) ? 1.0 : maximum(abs, v)
        r > 0 || (r = 1.0)
        n = length(i)
        u = cov.units[i[1]]
        # every label if there is space for them, otherwise every n-th one
        tk = 1:ceil(Int64, n / 40):n
        tt =
            title == "default" ?
            "Noise $(type === :cov ? "covariance" : "correlation"), $(uppercase(t)), " *
            "$n channel$(_pl(n))" : title
        ax = GLMakie.Axis(
            fig[1, 2k - 1];
            title = tt,
            xticks = (tk, cov.labels[i][tk]),
            yticks = (tk, cov.labels[i][tk]),
            xticklabelrotation = pi / 2,
            xautolimitmargin = (0, 0),
            yautolimitmargin = (0, 0),
            yreversed = true,
            aspect = DataAspect(),
            _AXIS_LOCK_KWARGS...,
        )
        _style_axis!(ax)
        hm = GLMakie.heatmap!(ax, 1:n, 1:n, m'; colormap = pal, colorrange = (-r, r))
        lbl =
            type === :cor ? "Correlation" : isempty(u) ? "Covariance" : "Covariance [$(u)²]"
        _colorbar!(fig[1, 2k], hm; ax = ax, label = lbl, labelsize = 16)
        gui && _hover_readout!(
            ax, cov.labels[i], type === :cor || isempty(u) ? "" : "$(u)²";
            xlabels = cov.labels[i],
        )
    end
    return fig
end
