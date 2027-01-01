export plot_topo
export plot_icatopo

"""
    plot_topo(s; <keyword arguments>)

Plot a topographical map of signal values across channel locations.

# Arguments

- `s::AbstractVector`: signal values to plot (one value per channel)
- `locs::DataFrame`: channel location data
- `ch::Union{Int64, AbstractVector{Int64}}=1:DataFrames.nrow(locs)`: channels to include; defaults to all rows in `locs`
- `sch::Union{Nothing, Int64, Vector{Int64}}=nothing`: significant channels to highlight (rows of `locs`, must be in `ch`)
- `bad::AbstractVector{<:Integer}=Int64[]`: rows of `locs` of bad channels, marked with a red × (also if they are not in `ch`, i.e. not interpolated)
- `cb::Bool=true`: if `true`, show colorbar
- `cb_title::String="[A.U.]"`: colorbar title
- `title::String=""`: plot title
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `imethod::Symbol=:tp`: interpolation method:
    - `:sh`: Shepard
    - `:mq`: Multiquadratic
    - `:imq`: Inverse Multiquadratic
    - `:tp`: ThinPlate
    - `:nn`: Nearest Neighbour
    - `:ga`: Gaussian
    - `:sib`: Sibson (natural neighbour)
    - `:sib1`: Sibson-1 (smooth natural neighbour)
    - `:lap`: Laplace (non-Sibsonian natural neighbour)
    - `:far`: Farin (C1 natural neighbour)
    - `:hiy`: Hiyoshi (C2 natural neighbour)
    - `:tri`: piecewise linear on Delaunay triangles
    - `:sph`: spherical spline (Perrin et al. 1989), fitted at the 3D channel positions if available (and `cart = false`)
- `nmethod::Symbol=:minmax`: method for normalization, see `normalize()`
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range (in the units of the plotted, possibly normalized, values); `nothing`: the range of the values. A fixed range makes several maps comparable (e.g. frames of an animation)
- `mask::Bool=false`: if `true`, the map is shown only near the channels (within 1.5 × the median distance between neighbouring channels), e.g. for montages covering a part of the head
- `extrapolate::Symbol=:head`: extrapolation of the map beyond the channels (extra points with the mean value of their neighbouring channels are added before the interpolation):
    - `:local`: only to points close to the channels: the map is shown within the convex hull of the channels, extended by the median distance between neighbouring channels (e.g. MEG, montages covering a part of the head)
    - `:head`: out to the head circle (the map fills the head)
    - `:box`: to a large box stretching beyond the head circle (the values at the edge of the head are not forced towards the channels near it); the map is shown within the head circle

    The spherical spline (`imethod = :sph`) extrapolates on the sphere and nearest neighbour interpolation (`:nn`) shows the values of the channels: only the clipping region of `extrapolate` is used.
- `contours::Int64=0`: plot contours (if > 0) over topo plot, number specifies how many levels to plot
- `smarkers::Bool=true`: if `true`, plot sensor markers over topography
- `smarker_color::Symbol=:black`: color of the sensor markers (highlighted sensors are gray, bad channels red)
- `slabels::Bool=true`: if `true`, plot sensor labels over topography
- `ps::Symbol=:l`: plot size:
    - `:l`: large (800×800 px)
    - `:m`: medium (300×300 px)
    - `:s`: small (100×100 px)
- `head::Bool=true`: if `true`, draw head outline
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates for XY plane and spherical coordinates for XZ and YZ planes
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)
- `threshold_method::Symbol=:reg`: thresholding method:
    - `:reg`: threshold whole topomap region (default)
    - `:loc`: threshold only at channel locations

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`plot_topo3d()`, `plot_topo_grid()`, `plot_locs()`
"""
function plot_topo(
    s::AbstractVector;
    locs::DataFrame,
    ch::Union{Int64, AbstractVector{Int64}} = 1:DataFrames.nrow(locs),
    sch::Union{Nothing, Int64, Vector{Int64}} = nothing,
    cb::Bool = true,
    cb_title::String = "[A.U.]",
    title::String = "",
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    imethod::Symbol = :tp,
    nmethod::Symbol = :minmax,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    mask::Bool = false,
    extrapolate::Symbol = :head,
    contours::Int64 = 0,
    smarkers::Bool = true,
    smarker_color::Symbol = :black,
    slabels::Bool = true,
    ps::Symbol = :l,
    head::Bool = true,
    cart::Bool = false,
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    threshold_method::Symbol = :reg,
    bad::AbstractVector{<:Integer} = Int64[],
)::GLMakie.Figure
    # locations are stored in their original units: scale the montage to the unit sphere
    locs = _locs_unit(locs)
    # validate
    _check_var(imethod, _IMETHODS, "imethod")
    _check_var(threshold_type, [:eq, :neq, :geq, :leq, :g, :l, :in, :bin], "threshold_type")
    _check_var(ps, [:l, :m, :s], "ps")
    _check_var(threshold_method, [:reg, :loc], "threshold_method")
    _check_var(extrapolate, _TOPO_EXTRAPOLATE, "extrapolate")
    contours >= 0 || throw(ArgumentError("contours must be ≥ 0."))
    isnothing(crange) || crange[1] < crange[2] ||
        throw(ArgumentError("crange[1] must be < crange[2]."))
    if !isnothing(sch)
        length(intersect(ch, sch)) == length(sch) ||
            throw(ArgumentError("Some sch channels were not found in ch."))
        !isnothing(threshold) &&
            throw(ArgumentError("Both sch and threshold cannot be specified."))
    end

    # set color palette
    pal = _palette(cmap; mono = mono)

    # number of channels
    ch_n = length(ch)

    # channel locations by labels
    local_locs = locs[ch, :]

    if cart
        # cartesian coordinates
        loc_x = local_locs.loc_x
        loc_y = local_locs.loc_y
    else
        # polar coordinates
        loc_x = zeros(ch_n)
        loc_y = zeros(ch_n)
        for idx in eachindex(ch)
            loc_x[idx], loc_y[idx] =
                pol2cart(local_locs.loc_radius[idx], local_locs.loc_theta[idx])
        end
    end

    # spherical spline: fit at the 3D positions (if available), the grid is mapped
    # onto the sphere by inverting the polar (azimuthal equidistant) projection
    loc_xyz = nothing
    if imethod === :sph && !cart
        xyz = Matrix{Float64}(local_locs[!, [:loc_x, :loc_y, :loc_z]])
        all(>(0), sum(abs2, xyz; dims = 2)) && (loc_xyz = xyz)
    end

    # plot parameters
    if ps === :l
        plot_size = (900, 900)
        marker_size = length(ch) > 64 ? 6 : length(ch) > 32 ? 9 : 12
        iter = 512
        font_size = 20
        label_size = length(ch) > 64 ? 11 : length(ch) > 32 ? 14 : 16
        lw = 2
        sw = 4
        !occursin("\n", title) && title !== "" && (title *= "\n")
    elseif ps === :m
        plot_size = (300, 300)
        marker_size = length(ch) > 64 ? 5 : length(ch) > 32 ? 6 : 8
        iter = 256
        font_size = 10
        label_size = length(ch) > 64 ? 5 : length(ch) > 32 ? 6 : 8
        cb_title = ""
        lw = 1
        sw = 2
    elseif ps === :s
        plot_size   = (100, 100)
        marker_size = length(ch) > 64 ? 3 : length(ch) > 32 ? 4 : 5
        iter        = 128
        font_size   = 5
        label_size  = 4
        title       = ""
        cb          = false
        contours    = 0
        cb_title    = ""
        lw          = 1
        sw          = 1
        slabels     = false
    end

    # extrapolation (extra points beyond the channels) and clipping region; the spherical
    # spline is fitted at the 3D positions and extrapolates on the sphere, nearest neighbour
    # interpolation shows the values of the channels (clipping only)
    ext = _topo_extrapolate(s, loc_x, loc_y, extrapolate)
    imethod === :nn && (
        ext = (
            x = Float64.(loc_x),
            y = Float64.(loc_y),
            s = Float64.(s),
            radius = ext.radius,
            polygon = ext.polygon,
        )
    )
    # interpolate signal (normalized after clipping, so that the color range describes the
    # visible map)
    s_interpolated, interpolated_x, interpolated_y =
        isnothing(loc_xyz) ? _interpolate2d(ext.s, ext.x, ext.y, iter, imethod, :none) :
        _interpolate2d(s, loc_x, loc_y, iter, imethod, :none; loc_xyz = loc_xyz)
    s_interpolated = s_interpolated'[:, end:-1:1]
    # clip: head circle (:head, :box) or extended convex hull of the channels (:local); the map
    # is kept a few grid steps beyond the clipping region, whose edge is drawn by a mask (white
    # area outside it, smooth edge)
    g = 3 * (interpolated_x[2] - interpolated_x[1])
    poly_g = _topo_polygon_out(ext.polygon, g)
    for i in eachindex(interpolated_x), j in eachindex(interpolated_y)
        px, py = interpolated_x[i], interpolated_y[j]
        outside =
            isempty(ext.polygon) ? hypot(px, py) > ext.radius + g :
            !_in_polygon(px, py, poly_g)
        outside && (s_interpolated[i, j] = NaN)
    end
    ok = .!isnan.(s_interpolated)
    any(ok) && (s_interpolated[ok] = normalize(s_interpolated[ok], nmethod))
    # show the map only near the channels (no extrapolation over areas without channels)
    if mask && length(loc_x) > 1
        nn = [
            minimum(
                hypot(loc_x[i] - loc_x[j], loc_y[i] - loc_y[j])
                for j in eachindex(loc_x) if j != i
            ) for i in eachindex(loc_x)
        ]
        md = 1.5 * median(nn[nn .> 0])
        for i in eachindex(interpolated_x), j in eachindex(interpolated_y)
            d = minimum(hypot.(loc_x .- interpolated_x[i], loc_y .- interpolated_y[j]))
            d > md && (s_interpolated[i, j] = NaN)
        end
    end
    s_interpolated_threshold = deepcopy(s_interpolated)

    # compute thresholded region before removing peripheral values
    threshold_idx = nothing
    if !isnothing(threshold)
        if threshold_method === :loc
            if threshold_type in [:eq, :neq, :geq, :leq, :g, :l]
                length(threshold) == 1 ||
                    throw(ArgumentError("threshold must contain a single value."))
            else
                length(threshold) == 2 ||
                    throw(ArgumentError("threshold must contain two values."))
                s_norm = normalize(s, nmethod)
                _check_tuple(threshold, extrema(s_norm), "threshold")
            end

            s_norm = normalize(s, nmethod)

            if threshold_type === :eq
                threshold_idx = findall(x -> x == threshold, s_norm)
            elseif threshold_type === :neq
                threshold_idx = findall(x -> x != threshold, s_norm)
            elseif threshold_type === :geq
                threshold_idx = findall(x -> x >= threshold, s_norm)
            elseif threshold_type === :leq
                threshold_idx = findall(x -> x <= threshold, s_norm)
            elseif threshold_type === :g
                threshold_idx = findall(x -> x > threshold, s_norm)
            elseif threshold_type === :l
                threshold_idx = findall(x -> x < threshold, s_norm)
            elseif threshold_type === :in
                threshold_idx =
                    findall(x -> x >= threshold[1] && x <= threshold[2], s_norm)
            elseif threshold_type === :bin
                threshold_idx =
                    findall(x -> x > threshold[1] && x < threshold[2], s_norm)
            end
        else
            _, bm = seg_extract(
                s_interpolated;
                threshold      = threshold,
                threshold_type = threshold_type,
            )
            s_interpolated_threshold[.!bm] .= NaN
        end
    end

    head12 =
        maximum(abs.(local_locs.loc_x)) < 1.2 &&
        maximum(abs.(local_locs.loc_y)) < 1.2 &&
        maximum(abs.(local_locs.loc_z)) < 1.2

    # limits: the head and the clipping region (e.g. MEG sensors outside the head outline)
    clip_r = isempty(ext.polygon) ? ext.radius : maximum(p -> hypot(p...), ext.polygon)
    lim = max(head12 ? 1.2 : 1.4, clip_r + 0.05)
    xl = (-lim, lim)
    yl = (-lim, lim)

    # prepare plot
    GLMakie.activate!(; title = "plot_topo()")
    fig = GLMakie.Figure(;
        size = plot_size,
        figure_padding = ps in [:l, :m] ? (20, 20, 20, 20) : (0, 0, 0, 0), # L R B T
    )

    # create axis with customizable properties
    ax = GLMakie.Axis(
        fig[1, 1];
        aspect = 1,
        xlabel = "",
        ylabel = "",
        title = title,
        xautolimitmargin = (0, 0),
        yautolimitmargin = (0, 0),
        backgroundcolor = :transparent,
        titlesize = font_size,
        _AXIS_LOCK_KWARGS...,
    )
    hidedecorations!(ax)
    hidespines!(ax)
    GLMakie.xlims!(ax, xl)
    GLMakie.ylims!(ax, yl)

    # color range: fixed or the range of the interpolated values
    c_range = isnothing(crange) ? extrema(s_interpolated[.!isnan.(s_interpolated)]) : crange

    if !isnothing(threshold) && threshold_method === :reg
        hm = GLMakie.heatmap!(
            ax,
            interpolated_x,
            interpolated_y,
            s_interpolated_threshold;
            colorrange = c_range,
            colormap   = pal,
        )
    else
        hm = GLMakie.heatmap!(
            ax,
            interpolated_x,
            interpolated_y,
            s_interpolated;
            colorrange = c_range,
            colormap = pal,
        )
    end

    # draw contours over the unthresholded heatmap
    # skipped when threshold_method === :reg because the thresholded heatmap
    # already marks the region visually.
    if contours > 0 &&
       (isnothing(threshold) || threshold_method === :loc)
        GLMakie.contour!(
            ax,
            interpolated_x,
            interpolated_y,
            s_interpolated;
            linestyle = :dash,
            levels = contours,
            linewidth = 0.5,
            color = :black,
        )
    end

    # mask: white area outside the clipping region (smooth edge; drawn before the head outline)
    edge =
        isempty(ext.polygon) ?
        [
            Point2f(ext.radius * cos(a), ext.radius * sin(a)) for
            a in range(0, 2π; length = 361)[1:360]
        ] :
        Point2f.(ext.polygon)
    big = 2 * lim
    outer = Point2f[(-big, -big), (big, -big), (big, big), (-big, big)]
    GLMakie.poly!(
        ax,
        GeometryBasics.Polygon(outer, [edge]);
        color = :white,
        strokewidth = 0,
    )

    # draw head outline
    head && _draw_head_outline!(ax; lw = lw)

    # draw electrodes, highlighting thresholded or significant channels
    # highlighted electrodes: 1.5 × the electrode size, with a thin outline
    hl_size = marker_size * 1.5
    hl_sw = max(1, sw / 2)
    highlight =
        !isnothing(sch) || (!isnothing(threshold) && threshold_method === :loc)
    if smarkers
        if (isnothing(threshold) && isnothing(sch)) ||
           (!isnothing(threshold) && threshold_method === :reg)
            for idx = 1:ch_n
                GLMakie.scatter!(
                    ax, loc_x[idx], loc_y[idx];
                    markersize = marker_size,
                    color = smarker_color,
                )
            end

        elseif threshold_method === :loc
            for idx = 1:ch_n
                if idx in threshold_idx
                    GLMakie.scatter!(
                        ax, loc_x[idx], loc_y[idx];
                        markersize  = hl_size,
                        color       = :gray,
                        strokewidth = hl_sw,
                        strokecolor = :black,
                    )
                else
                    GLMakie.scatter!(
                        ax, loc_x[idx], loc_y[idx];
                        markersize = marker_size,
                        color = smarker_color,
                    )
                end
            end

        elseif !isnothing(sch)
            for idx = 1:ch_n
                if ch[idx] in sch
                    GLMakie.scatter!(
                        ax, loc_x[idx], loc_y[idx];
                        markersize  = hl_size,
                        color       = :gray,
                        strokewidth = hl_sw,
                        strokecolor = :black,
                    )
                else
                    GLMakie.scatter!(
                        ax, loc_x[idx], loc_y[idx];
                        markersize = marker_size,
                        color      = smarker_color,
                    )
                end
            end
        end
    end

    # bad channels (rows of locs, also if they are not interpolated): red ×
    if smarkers && !isempty(bad)
        for r in bad
            bx, by =
                cart ? (locs.loc_x[r], locs.loc_y[r]) :
                pol2cart(locs.loc_radius[r], locs.loc_theta[r])
            GLMakie.scatter!(
                ax,
                bx,
                by;
                marker = :xcross,
                markersize = hl_size,
                color = :red,
            )
        end
    end

    # labels below the electrode markers (offset in pixels, independent of the plot scale)
    label_align = smarkers ? (:center, :top) : (:center, :center)
    # (below the largest marker drawn, so that highlighted electrodes do not cover the labels)
    m_extent = smarkers && highlight ? hl_size / 2 + hl_sw : marker_size / 2
    label_offset = smarkers ? (0, -(m_extent + 2)) : (0, 0)

    # draw labels
    if slabels
        # bad channels that are not interpolated
        for r in setdiff(bad, ch)
            bx, by =
                cart ? (locs.loc_x[r], locs.loc_y[r]) :
                pol2cart(locs.loc_radius[r], locs.loc_theta[r])
            GLMakie.text!(
                bx, by;
                text = locs.label[r],
                align = label_align,
                offset = label_offset,
                fontsize = label_size,
                color = :red,
            )
        end
        # local_locs = locs[ch, :]: the i-th interpolated channel is at (loc_x[i], loc_y[i])
        for i in eachindex(local_locs.label)
            GLMakie.text!(
                loc_x[i],
                loc_y[i];
                text = local_locs.label[i],
                align = label_align,
                offset = label_offset,
                fontsize = label_size,
            )
        end
    end

    # draw colorbar
    if cb
        # the colorbar is as high as the topomap (the plot area of the axis,
        # which is smaller than the layout cell because of aspect = 1); both
        # are centered vertically in the same layout row
        _colorbar!(
            fig[1, 2],
            hm;
            ax = ax,
            n = ps === :s ? 3 : 5,
            label = cb_title,
            labelsize = font_size - 4,
            ticklabelsize = font_size - 4,
            width = ps === :l ? 20 : 10,
        )
        rowsize!(fig.layout, 1, ax.scene.viewport[].widths[2])
        colgap!(fig.layout, 10)
    end

    resize_to_layout!(fig)

    return fig
end

"""
    plot(obj, :topo; <keyword arguments>)

Plot a topographical map of signal values from a NEURO object with customizable visualization options.

For NIRS objects, each channel (source-detector pair) is located at the midpoint between its source and detector; select channels of one type (e.g. `ch = get_channel(obj; type = "nirs_hbo")`) and give one value per channel in `data`.

For planar gradiometers of MEG (`ch = "grad"`), the values of the two sensors of each pair (e.g. `MEG 0112` and `MEG 0113`), which are at the same position, are combined (`gmethod`) and the pair is shown as one sensor (`MEG 011x`); the map of the root mean square is always positive and largest above the active sources. To show one orientation with its sign, select its sensors, e.g. `ch = r"MEG.*2\$"`. Magnetometers and gradiometers cannot be shown in one map.

With `file_name`, the maps of several time points (`tpos`, e.g. `0:0.01:0.5`) are saved as an animation. All frames have the same color range: `crange`, the range of the values at the time points (`nmethod = :none`) or (−1, 1) (`nmethod = :minmax`); other normalizations require `crange`. Use `nmethod = :none` to show changes of the amplitude: with a normalization each frame is normalized separately. The time is shown in the title (`title`: text before the time, `""`: no title).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `data::Union{Nothing, AbstractArray}=nothing`: external data to plot:
    - `Vector`: one value per channel, in the order of the channels in `obj`
    - `Matrix`: (channels × values), averaged by channels, or one map per column (`amethod = :none`)
    - `nothing`: use data from NEURO object at specified time point(s) (default)
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the interpolation; bad channels are always marked with a red × (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `sch::Union{Nothing, String, Vector{String}, Regex}=nothing`: significant channels to highlight
- `tpos::Union{Nothing, Real, AbstractVector}=nothing`: time point in seconds to plot (for averaged objects: time relative to the event in the averaged waveform), ignored if `data` is provided; several time points: one map per time point, arranged in `nr` rows and `nc` columns, with one shared colorbar (color range: `crange`, otherwise (−1, 1) for `nmethod = :minmax` or the range of the values at the time points for `nmethod = :none`; with other normalizations each map has its own colorbar)
- `title::Union{String, Vector{String}}="default"`: plot title; several maps: title above all maps, or a list with the title of each map
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `cb::Bool=true`: if `true`, show colorbar
- `cb_title::String="default"`: colorbar title
- `amethod::Symbol=:mean`: averaging method for matrix data:
    - `:mean`: mean averaging
    - `:median`: median averaging
    - `:none`: no averaging: one map per column, arranged in `nr` rows and `nc` columns, with one shared colorbar (as for several time points, see `tpos`)
- `gmethod::Symbol=:rms`: how the pairs of planar gradiometers are combined (the pair is bad or significant if any of its sensors is):
    - `:rms`: root mean square, for signals
    - `:mean`: mean, for values that are already positive, e.g. power
- `imethod::Symbol=:tp`: interpolation method:
    - `:sh`: Shepard
    - `:mq`: Multiquadratic
    - `:imq`: Inverse Multiquadratic
    - `:tp`: ThinPlate
    - `:nn`: Nearest Neighbour
    - `:ga`: Gaussian
    - `:sib`: Sibson (natural neighbour)
    - `:sib1`: Sibson-1 (smooth natural neighbour)
    - `:lap`: Laplace (non-Sibsonian natural neighbour)
    - `:far`: Farin (C1 natural neighbour)
    - `:hiy`: Hiyoshi (C2 natural neighbour)
    - `:tri`: piecewise linear on Delaunay triangles
    - `:sph`: spherical spline (Perrin et al. 1989), fitted at the 3D channel positions if available (and `cart = false`)
- `nmethod::Symbol=:minmax`: method for normalization, see `normalize()`
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range (in the units of the plotted, possibly normalized, values); `nothing`: the range of the values. A fixed range makes several maps comparable (e.g. frames of an animation)
- `mask::Union{Nothing, Bool}=nothing`: if `true`, the map is shown only near the channels (within 1.5 × the median distance between neighbouring channels); `nothing`: `true` for NIRS channels, whose optodes usually cover only a part of the head
- `extrapolate::Symbol=:auto`: extrapolation of the map beyond the channels: `:local` (within the extended convex hull of the channels), `:head` (out to the head circle) or `:box` (to a large box beyond the head circle, shown within the head circle), see `plot_topo(s; locs)`; `:auto`: `:local` for MEG and NIRS channels, `:head` otherwise. MEG sensors are placed as in the helmet (polar radius: the angle from the vertex / 90°), so that the sensors below the equator of the head lie outside the head outline
- `contours::Int64=0`: plot contours (if > 0) over topo plot, number specifies how many levels to plot
- `smarkers::Bool=true`: if `true`, plot sensor markers over topography
- `smarker_color::Symbol=:black`: color of the sensor markers (highlighted sensors are gray, bad channels red)
- `slabels::Bool=true`: if `true`, plot sensor labels over topography
- `ps::Symbol=:l`: plot size:
    - `:l`: large (800×800 px)
    - `:m`: medium (300×300 px)
    - `:s`: small (100×100 px)
- `head::Bool=true`: if `true`, draw head outline
- `cart::Bool=false`: if `true`, use Cartesian coordinates, otherwise use polar coordinates for XY plane and spherical coordinates for XZ and YZ planes
- `threshold::Union{Nothing, Real, Tuple{Real, Real}}=nothing`: threshold for marking regions
    - if `Real`, use a single threshold value
    - if `Tuple{Real, Real}`, use a range for `:in` or `:bin` thresholding
- `threshold_type::Symbol=:neq`: rule for thresholding:
    - `:eq`: values equal to threshold
    - `:neq`: values not equal to threshold
    - `:geq`: values ≥ threshold
    - `:leq`: values ≤ threshold
    - `:g`: values > threshold
    - `:l`: values < threshold
    - `:in`: values in the threshold range (inclusive)
    - `:bin`: values in the threshold range (exclusive)
- `threshold_method::Symbol=:reg`: thresholding method:
    - `:reg`: threshold whole topomap region (default)
    - `:loc`: threshold only at channel locations
- `nr::Int64=1`: number of rows of several maps (time points `tpos` or columns of `data`)
- `nc::Int64=0`: number of columns of several maps; `0`: as many as needed for `nr` rows
- `file_name::String=""`: save an animation of the time points `tpos` (one frame per time point) to this file (`.mp4`, `.mkv`, `.webm`, `.gif`); no window is shown
- `fps::Int64=10`: frames (time points) per second of the animation
- `gui::Bool=true`: if `true`, the plot is interactive: channel and its value (before the normalization) at the nearest electrode, only for a single map under the mouse cursor

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `file_name`

# See also

`plot_topo()`, `plot(obj, :topo3d)`, `plot_topo_grid()`, `plot(obj, :locs)`

# Examples

```julia
# the mean of the first 2 s
plot(eeg, :topo; ch = "eeg", tpos = 1.5)
# external values
bp = band_power(eeg; ch = "eeg", flim = (8, 13))
plot(eeg, :topo; ch = "eeg", data = bp[:, 1], cb_title = "Alpha power")
# one map per column of a matrix (e.g. weights of 3 components), the same colors in all maps
w = randn(length(get_channel(eeg; ch = "eeg")), 3)
plot(eeg, :topo; ch = "eeg", data = w, amethod = :none, nmethod = :none, crange = (-3, 3),
    title = ["C1", "C2", "C3"], slabels = false, ps = :m)
# planar gradiometers: root mean square of each pair
plot(erf, :topo; ch = "grad", tpos = 0.1, nmethod = :none, cb_title = "[fT/cm]")
# animation, 10 frames per second
plot(eeg, :topo; ch = "eeg", tpos = 1:0.02:3, nmethod = :none, file_name = "topo.mp4")
```
"""
function plot(obj::NA.NEURO, ::Val{:topo}; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_element_topo(obj; kwargs...)
end

function _plot_element_topo(
    obj::NA.NEURO;
    data::Union{Nothing, AbstractArray} = nothing,
    ch::Union{String, Vector{String}, Regex},
    sch::Union{Nothing, String, Vector{String}, Regex} = nothing,
    tpos::Union{Nothing, Real, AbstractVector} = nothing,
    title::Union{String, Vector{String}} = "default",
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    cb::Bool = true,
    cb_title::String = "default",
    amethod::Symbol = :mean,
    gmethod::Symbol = :rms,
    imethod::Symbol = :tp,
    nmethod::Symbol = :minmax,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    mask::Union{Nothing, Bool} = nothing,
    extrapolate::Symbol = :auto,
    contours::Int64 = 0,
    smarkers::Bool = true,
    smarker_color::Symbol = :black,
    slabels::Bool = true,
    ps::Symbol = :l,
    head::Bool = true,
    cart::Bool = false,
    threshold::Union{Nothing, Real, Tuple{Real, Real}} = nothing,
    threshold_type::Symbol = :neq,
    threshold_method::Symbol = :reg,
    nr::Int64 = 1,
    nc::Int64 = 0,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    file_name::String = "",
    fps::Int64 = 10,
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # NIRS optical channels: the values belong to channels (source-detector pairs), located
    # at the midpoints of their optodes; other channels (e.g. EEG recorded with NIRS) keep
    # their locations (the data are shared, not copied)
    if _nirs_n_opt(obj.header.recording) > 0
        cl = _nirs_chlocs(obj)
        other = obj.locs[
            in(labels(obj)).(obj.locs[!, :label]) .& .!in(cl[!, :label]).(obj.locs[!, :label]),
            :,
        ]
        obj = NA.NEURO(
            obj.header, obj.history, obj.markers,
            DataFrames.nrow(other) == 0 ? cl : vcat(cl, other; cols = :union),
            obj.time_pts, obj.epoch_time, obj.data,
        )
    end

    # several maps (time points or columns of the data): the same settings of all maps
    _check_var(amethod, [:mean, :median, :none], "amethod")
    animation = !isempty(file_name)
    animation && _check_animation(file_name, fps)
    by_col = data isa AbstractMatrix && amethod === :none
    by_time = isnothing(data) && tpos isa AbstractVector && length(tpos) > 1
    animation && !by_time &&
        throw(ArgumentError("An animation requires several time points (tpos)."))
    n = by_col ? size(data, 2) : by_time ? length(tpos) : 1
    several = by_col || by_time
    if title isa Vector
        animation && throw(ArgumentError("title of an animation must be a single text."))
        length(title) == n || throw(
            ArgumentError(
                "Number of titles ($(length(title))) must equal the number of maps ($n).",
            ),
        )
        several || (title = only(title))
    end
    if several
        kw = (;
            ch, sch, cmap, mono, cb_title, imethod, gmethod, nmethod, mask, extrapolate,
            contours, smarkers, smarker_color, slabels, ps, head, cart, threshold, threshold_type,
            threshold_method, exclude_bad_channels, gui = false,
        )
        chi = get_channel(obj; ch = ch)
        isempty(chi) && throw(ArgumentError("No channels selected."))
        if by_col
            isnothing(tpos) || _info("tpos is ignored when data is provided")
            n > 0 || throw(ArgumentError("data has no columns."))
            size(data, 1) == length(chi) || throw(
                ArgumentError(
                    "Number of rows of data ($(size(data, 1))) must equal the number of channels ($(length(chi))).",
                ),
            )
        end
        # shared color range: given, the range of the normalized maps (minmax) or of the values
        shared = !isnothing(crange) || nmethod in (:minmax, :none)
        if isnothing(crange) && nmethod === :minmax
            crange = (-1.0, 1.0)
        elseif isnothing(crange) && nmethod === :none
            crange = _topo_crange(
                obj, chi, by_col ? data : tpos;
                gmethod = gmethod, exclude_bad_channels = exclude_bad_channels,
            )
        end
    end

    # animation: one frame per time point
    if animation
        shared || throw(
            ArgumentError("An animation with nmethod = :$nmethod requires crange."),
        )
        nmethod === :none || _info(
            "Each frame is normalized separately; use nmethod = :none to show changes of the amplitude",
        )
        ts = _topo_values(obj, chi, tpos).t
        _record_frames(length(ts), file_name, fps) do i
            return _plot_element_topo(
                obj;
                kw..., tpos = ts[i], title = _topo_frame_title(title, ts[i]), cb = cb,
                crange = crange,
            )
        end
        return nothing
    end

    # one map per time point or column, arranged in nr × nc, with one shared colorbar
    if several
        nr >= 1 || throw(ArgumentError("nr must be ≥ 1."))
        nc >= 0 || throw(ArgumentError("nc must be ≥ 0."))
        nc == 0 ? (nc = ceil(Int64, n / nr)) : (nr * nc >= n || (nr = ceil(Int64, n / nc)))
        figs = [
            _plot_element_topo(
                obj;
                kw..., data = by_col ? data[:, i] : nothing, tpos = by_col ? nothing : tpos[i],
                title = title isa Vector ? title[i] : "default", cb = cb && !shared,
                crange = crange,
            ) for i = 1:n
        ]
        fig = plot_compose(figs; layout = (nr, nc))
        if cb && shared
            # as high as the grid of the maps (images of the maps, several rows)
            _colorbar!(
                fig[1, 2];
                ax = [c for c in fig.content if c isa GLMakie.Axis],
                height = GLMakie.Auto(),
                colormap = _palette(cmap; mono = mono),
                limits = crange,
                label = cb_title == "default" ? "[A.U.]" : cb_title,
                width = ps === :l ? 20 : 10,
            )
        end
        title isa Vector || title in ("default", "") ||
            GLMakie.Label(fig[0, :], title; fontsize = 18, font = :bold, tellwidth = false)
        resize_to_layout!(fig)
        return fig
    end
    tpos isa AbstractVector && (tpos = first(tpos))

    # validate
    contours >= 0 || throw(ArgumentError("contours must be ≥ 0."))
    _check_var(imethod, _IMETHODS, "imethod")
    _check_var(gmethod, [:rms, :mean], "gmethod")
    _check_var(
        nmethod,
        [
            :zscore, :minmax, :log, :log10, :neglog, :neglog10,
            :neg, :pos, :perc, :gauss, :invroot, :n,
            :softmax, :sigmoid, :mad, :rank, :none,
        ],
        "nmethod",
    )

    # resolve channel names to integer indices, optionally skipping bad channels
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))

    # significant channels (names, a list of names or a Regex): must be among ch
    sch_labels = nothing
    if !isnothing(sch)
        sch_idx = get_channel(obj; ch = sch)
        sch_idx = sch_idx isa Integer ? [sch_idx] : sch_idx
        isempty(sch_idx) && throw(ArgumentError("sch channels not found."))
        issubset(sch_idx, ch) ||
            throw(ArgumentError("Some sch channels were not found in ch."))
        sch_labels = labels(obj)[sch_idx]
    end

    length(ch) >= 2 || throw(ArgumentError("plot(obj, :topo) requires ≥ 2 channels."))
    isnothing(mask) &&
        (mask = all(t -> startswith(t, "nirs"), obj.header.recording[:channel_type][ch]))

    chs = intersect(obj.locs[!, :label], labels(obj)[ch])
    locs = Base.filter(:label => in(chs), _locs_unit(obj.locs))
    _check_ch_locs(ch, labels(obj), obj.locs[!, :label])
    # MEG: sensors of the helmet around the head; extrapolation: local for MEG and NIRS
    types = obj.header.recording[:channel_type][ch]
    _check_topo_meg(types)
    is_meg = any(in(("mag", "grad")), types)
    is_meg && (locs = _locs_helmet(locs; dev_head = _dev_head(obj)))
    _check_var(extrapolate, [:auto, _TOPO_EXTRAPOLATE...], "extrapolate")
    extrapolate === :auto &&
        (extrapolate = is_meg || all(t -> startswith(t, "nirs"), types) ? :local : :head)
    !isnothing(sch_labels) && (sch = _find_bylabel(locs, sch_labels))

    # prepare data or time position
    # units of the values: from the colorbar title if it describes them, otherwise of the
    # channels (not known for the given data)
    units = if cb_title != "default" && nmethod === :none
        _label_units(cb_title)
    else
        isnothing(data) ? _ch_units(obj, labels(obj)[ch[1]]) : ""
    end
    if isnothing(data)
        isnothing(tpos) && throw(ArgumentError("Either tpos or data must be provided."))
        # averages: tpos is the time relative to the event (epoch time) in the
        # averaged waveform (epoch 1); otherwise the time from the start of the recording
        is_avg = _is_avg(obj)
        tp = is_avg ? obj.epoch_time : obj.time_pts
        tpos >= tp[1] || throw(ArgumentError("tpos must be ≥ $(tp[1])"))
        tpos <= tp[end] || throw(ArgumentError("tpos must be ≤ $(tp[end])"))

        tpos_idx = vsearch(tpos, tp)
        title == "default" && (title = "$(round(tp[tpos_idx]; digits = 3)) s")

        data = if nepochs(obj) == 1 || is_avg
            obj.data[ch, tpos_idx, 1]
        else
            reshape(obj.data, size(obj.data, 1), size(obj.data, 2) * size(obj.data, 3))[
                ch, tpos_idx,
            ]
        end

    else
        !isnothing(tpos) && _info("tpos is ignored when data is provided")
        if ndims(data) == 2
            data = amethod === :mean ? mean(data; dims = 2)[:] : median(data; dims = 2)[:]
        end
        length(data) == length(ch) || throw(
            ArgumentError(
                "Number of data values ($(length(data))) must equal the number of channels ($(length(ch))).",
            ),
        )
        title == "default" && (title = "")
    end

    # colorbar title
    cb_title == "default" && (cb_title = "[A.U.]")

    # values in the order of the locations (matched by label)
    val = Dict(zip(labels(obj)[ch], data))
    data = [val[l] for l in locs[!, :label]]
    # bad channels: marked on the map; with exclude_bad_channels they are not used for the
    # interpolation
    bad_lbl = Set(labels(obj)[ch][obj.header.recording[:bad_channel][ch]])
    bad_rows = findall(in(bad_lbl), locs[!, :label])
    # planar gradiometers: one value for each pair
    if "grad" in types
        grad_lbl = Set(labels(obj)[ch][types .== "grad"])
        pairs = _topo_grad_pairs(
            locs, data, in(grad_lbl).(locs[!, :label]); method = gmethod,
        )
        at(r) = findall(g -> any(in(r), g), pairs.rows)
        bad_rows = at(bad_rows)
        isnothing(sch) || (sch = at(sch))
        locs, data = pairs.locs, pairs.values
    end
    ch_rows =
        exclude_bad_channels ? setdiff(1:DataFrames.nrow(locs), bad_rows) :
        collect(1:DataFrames.nrow(locs))
    length(ch_rows) >= 2 ||
        throw(ArgumentError("plot(obj, :topo) requires ≥ 2 channels that are not bad."))
    # highlighted channels: only the interpolated ones
    isnothing(sch) || (sch = Int64[r for r in sch if r in ch_rows])

    fig = plot_topo(
        data[ch_rows];
        locs             = locs,
        ch               = ch_rows,
        bad              = bad_rows,
        sch              = sch,
        cb               = cb,
        cb_title         = cb_title,
        title            = title,
        cmap             = cmap,
        mono             = mono,
        imethod          = imethod,
        nmethod          = nmethod,
        crange           = crange,
        mask             = mask,
        extrapolate      = extrapolate,
        contours         = contours,
        smarkers         = smarkers,
        smarker_color    = smarker_color,
        slabels          = slabels,
        ps               = ps,
        head             = head,
        cart             = cart,
        threshold        = threshold,
        threshold_type   = threshold_type,
        threshold_method = threshold_method,
    )

    # channel and its value under the mouse cursor
    if gui
        x, y = _topo_grid_xy(_locs_unit(locs), cart)
        _hover_points!(
            _main_axis(fig), x[ch_rows], y[ch_rows],
            locs[ch_rows, :label] .* "\n" .* _hover_value.(data[ch_rows], units),
        )
    end

    return fig
end

"""
    plot_icatopo(obj; <keyword arguments>)

Create a topographical plot of Independent Component Analysis (ICA) components from EEG/MEG data.

For planar gradiometers of MEG, the maps show the root mean square of the two sensors of each pair (see `plot_topo()`).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object containing channel locations and data
- `ic::Union{Nothing, Matrix{Float64}, Array{Float64, 3}}=nothing`: ICA components IC(1)..IC(n), shape (n, samples); epoched objects: (n, samples, epochs); `nothing`: calculated with `ica_decompose()` (other keyword arguments, e.g. `n`, `method`, `rng`, are passed to it)
- `ic_mw::Union{Nothing, Matrix{Float64}}=nothing`: weighting matrix for ICA components; given together with `ic`
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `ic_idx::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}}=nothing`: component indices to plot; `nothing`: all components
- `tpos::Union{Nothing, Real, AbstractVector}`: time point(s) in seconds to plot, ignored if `data` is provided
- `imethod::Symbol=:tp`: interpolation method:
    - `:sh`: Shepard
    - `:mq`: Multiquadratic
    - `:imq`: Inverse Multiquadratic
    - `:tp`: ThinPlate
    - `:nn`: Nearest Neighbour
    - `:ga`: Gaussian
    - `:sib`: Sibson (natural neighbour)
    - `:sib1`: Sibson-1 (smooth natural neighbour)
    - `:lap`: Laplace (non-Sibsonian natural neighbour)
    - `:far`: Farin (C1 natural neighbour)
    - `:hiy`: Hiyoshi (C2 natural neighbour)
    - `:tri`: piecewise linear on Delaunay triangles
    - `:sph`: spherical spline (Perrin et al. 1989), fitted at the 3D channel positions if available (and `cart = false`)
- `nmethod::Symbol=:minmax`: method for normalization, see `normalize()`
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range (in the units of the plotted, possibly normalized, values); `nothing`: the range of the values. A fixed range makes several maps comparable (e.g. frames of an animation)
- `contours::Int64=0`: number of contour levels to plot
- `cmap::Symbol=:bluesreds`: color map
- `smarkers::Bool=true`: if `true`, plot sensor markers over topography
- `ps::Symbol=:l`: plot size:
    - `:l`: large (800×800 px)
    - `:m`: medium (300×300 px)
    - `:s`: small (100×100 px)

# Returns

- `GLMakie.Figure`: the plotted figure

# See also

`ica_decompose()`, `ica_find_artifacts()`, `plot_ica()`, `plot_topo()`

# Examples

```julia
i = ica_decompose(eeg; ch = "eeg", n = 15)
plot_icatopo(eeg; ch = "eeg", ic = i.ic, ic_mw = i.ic_mw, ic_idx = 1:4, tpos = 5)
```
"""
function plot_icatopo(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    ic::Union{Nothing, Matrix{Float64}, Array{Float64, 3}} = nothing,
    ic_mw::Union{Nothing, Matrix{Float64}} = nothing,
    ic_idx::Union{Nothing, Int64, Vector{Int64}, AbstractUnitRange{Int64}} = nothing,
    tpos::Union{Nothing, Real, AbstractVector},
    imethod::Symbol = :tp,
    nmethod::Symbol = :minmax,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    contours::Int64 = 0,
    cmap::Symbol = :bluesreds,
    smarkers::Bool = true,
    ps::Symbol = :l,
    kwargs...,
)::GLMakie.Figure
    ic, ic_mw, _, _ = _plot_obj_ica(obj, ch, ic, ic_mw, nothing; kwargs...)
    isnothing(ic_idx) && (ic_idx = axes(ic, 1))
    ic_idx = vcat(ic_idx)
    fig_topo = GLMakie.Figure[]
    for idx in eachindex(ic_idx)
        obj_tmp = ica_remove(
            obj;
            ch     = ch,
            ic     = ic,
            ic_mw  = ic_mw,
            ic_idx = ic_idx[idx],
            keep   = true,
        )
        fig_tmp = plot_topo(
            obj_tmp;
            ch       = ch,
            tpos     = tpos,
            title    = "IC $(ic_idx[idx])",
            imethod  = imethod,
            nmethod  = nmethod,
            crange   = crange,
            contours = contours,
            cmap     = cmap,
            smarkers = smarkers,
            ps       = ps,
            cb       = true,
            gui      = false,
        )
        push!(fig_topo, fig_tmp)
    end

    return plot_compose(fig_topo; layout = (1, length(ic_idx)))
end
