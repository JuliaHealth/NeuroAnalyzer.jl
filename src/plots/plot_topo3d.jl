export plot_topo3d

# positions (rows) of the vertices `V` on the scalp along the directions `E` (unit vectors,
# rows) from the center `c`: the outermost vertex within 3° of the direction (the closest
# vertex if there is none), slightly outside the scalp
function _topo3d_on_scalp(
    V::AbstractMatrix{<:Real},
    U::AbstractMatrix{<:Real},
    E::AbstractMatrix{<:Real},
    c::AbstractVector{<:Real},
)::Matrix{Float64}
    R = sqrt.(vec(sum(abs2, V .- c'; dims = 2)))
    out = zeros(size(E, 1), 3)
    for i in axes(E, 1)
        cosv = U * E[i, :]
        k = findall(>(cosd(3)), cosv)
        isempty(k) && (k = [argmax(cosv)])
        out[i, :] = c .+ E[i, :] .* (1.01 * maximum(R[k]))
    end
    return out
end

# unit vectors of the rows of X
_topo3d_unit(X::AbstractMatrix{<:Real})::Matrix{Float64} =
    X ./ sqrt.(sum(abs2, X; dims = 2))

"""
    plot_topo3d(s; <keyword arguments>)

Plot a topographical map of channel values on a 3D head: the ICBM152 template scalp (Brainstorm) or the scalp of the subject (`mesh`).

The head and the channel locations are placed as in `plot_locs3d()`: on the spherical head model (`frame = :sphere`, the head fitted to the locations) or at the real positions of the electrodes (`frame = :head`, e.g. after `coregister()` and `locs_project()`). The values are interpolated with a spherical spline (Perrin et al. 1989, as `plot_topo(; imethod = :sph)`) fitted on the sphere of the electrodes (`frame = :sphere`: the unit sphere; `frame = :head`: the sphere fitted to the electrodes), and evaluated at the vertices of the scalp mapped onto this sphere by their direction from its center. Vertices outside the coverage of the electrodes (e.g. the face, the neck, below the lowest ring of electrodes) fade to gray instead of being extrapolated (`coverage`).

With `gui = true` the plot is shown in an interactive window: rotate (left mouse button), zoom (mouse wheel), pan (right mouse button) and keyboard shortcuts: `HOME` (initial view), `r` (right), `l` (left), `f` (front), `b` (back), `t` (top), `s` (save as PNG).

# Arguments

- `s::AbstractVector{<:Real}`: values (one per channel of `ch`)
- `locs::DataFrame`: channel location data
- `ch::Union{Int64, AbstractVector{Int64}}=1:DataFrames.nrow(locs)`: rows of `locs` of the values
- `bad::AbstractVector{<:Integer}=Int64[]`: rows of `locs` of bad channels, marked with a red × (also if they are not in `ch`, i.e. not interpolated)
- `mesh::Union{Nothing, NeuroAnalyzer.SURFACE}=nothing`: scalp surface of the subject (e.g. `scalp_surface()`, `import_surf()`, `import_bst_surf()`, the outer surface of a BEM model); `nothing`: the ICBM152 template scalp
- `landmarks::Union{Nothing, DataFrame}=nothing`: anatomical landmarks of `mesh` (`import_landmarks()`: nasion, LPA, RPA, in the coordinates of `mesh`); `nothing`: `mesh` must be in the head frame (`frame = :head`, see `surface_transform()`)
- `frame::Symbol=:sphere`: coordinates of the locations:
    - `:sphere`: spherical head model (any unit, scaled to the unit sphere; Fpz, T7, Oz, T8 on the equator, Cz on top), the head is fitted to the locations
    - `:head`: head frame of the anatomical landmarks (Cartesian, e.g. after `locs_transform()` with `head_frame()`, coordinate system `"CapTrak"`); locations and head get the same transform, so the electrodes are at their real positions on the scalp
- `unit::Union{Nothing, String}=nothing`: unit of the locations with `frame = :head`: `"m"`, `"cm"` or `"mm"`; `nothing`: guessed from the size of the head (see `locs_coord()`)
- `coverage::Real=0.5`: extent of the map beyond the electrodes, in median angles between neighbouring electrodes: the colors fade to gray between `coverage` and `coverage + 0.5` times this angle from the nearest electrode, the vertices beyond are gray (no value); `Inf`: the whole head is colored (extrapolated)
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range; `nothing`: symmetric around 0 for values of both signs, otherwise the range of the values
- `cb::Bool=true`: if `true`, show colorbar
- `cb_title::String=""`: colorbar title
- `title::String=""`: plot title
- `smarkers::Bool=true`: if `true`, plot sensor markers on the scalp
- `slabels::Bool=true`: if `true`, plot sensor labels
- `head_labels::Bool=false`: if `true`, plot the labels of the landmarks (NAS, IN, LPA, RPA)
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees
- `gui::Bool=true`: if `true`, keep window open and interactive

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window)

# See also

`plot_topo()`, `plot_topo_grid()`
"""
function plot_topo3d(
    s::AbstractVector{<:Real};
    locs::DataFrame,
    ch::Union{Int64, AbstractVector{Int64}} = 1:DataFrames.nrow(locs),
    bad::AbstractVector{<:Integer} = Int64[],
    mesh::Union{Nothing, NA.SURFACE} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
    frame::Symbol = :sphere,
    unit::Union{Nothing, String} = nothing,
    coverage::Real = 0.5,
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "",
    title::String = "",
    smarkers::Bool = true,
    slabels::Bool = true,
    head_labels::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    gui::Bool = true,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_var(frame, [:sphere, :head], "frame")
    ch = ch isa Integer ? [ch] : collect(Int64, ch)
    nl = DataFrames.nrow(locs)
    all(i -> 1 <= i <= nl, ch) || throw(ArgumentError("ch must be in [1, $nl]."))
    all(i -> 1 <= i <= nl, bad) || throw(ArgumentError("bad must be in [1, $nl]."))
    length(s) == length(ch) || throw(
        ArgumentError(
            "Number of values ($(length(s))) must equal the number of channels ($(length(ch))).",
        ),
    )
    length(ch) >= 3 || throw(ArgumentError("plot_topo3d() requires ≥ 3 channels."))
    all(isfinite, s) || throw(ArgumentError("s must contain only finite values."))
    coverage > 0 || throw(ArgumentError("coverage must be > 0."))
    isnothing(crange) || crange[1] < crange[2] ||
        throw(ArgumentError("crange[1] must be < crange[2]."))
    isnothing(mesh) && !isnothing(landmarks) &&
        throw(ArgumentError("landmarks are used only with mesh."))

    # positions of the locations in the coordinates of plot_locs3d() (the unit sphere of the
    # spherical head model)
    if frame === :head
        u = isnothing(unit) ? _locs_guess_unit(locs) : unit
        _check_var(u, ["m", "cm", "mm"], "unit")
        sc = u == "m" ? 1000.0 : u == "cm" ? 10.0 : 1.0
        P = _locs3d_sphere(sc .* Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]]))
    else
        locs = _locs_unit(locs)
        P = zeros(nl, 3)
        for i = 1:nl
            P[i, :] .=
                sph2cart(locs.loc_radius_sph[i], locs.loc_theta_sph[i], locs.loc_phi_sph[i])
        end
    end
    all(isfinite, P[ch, :]) && all(>(0), sum(abs2, P[ch, :]; dims = 2)) ||
        throw(ArgumentError("The channels must have 3D locations."))

    # head surface and landmarks in the same coordinates
    if isnothing(mesh)
        tmpl = _locs3d_template()
        V = copy(tmpl.head.vertices)
        F = tmpl.head.faces
        lm = tmpl.landmarks
    else
        V, lm_ext = _locs3d_external(mesh, landmarks)
        F = mesh.faces
        lm = something(lm_ext, _locs3d_template().landmarks)
    end
    # spherical head model: the head is scaled to the median distance of the channels from
    # the center (as in plot_locs3d())
    head_r = 1.0
    if frame === :sphere
        rd = [LinearAlgebra.norm(P[i, :]) for i in ch]
        head_r = median(rd)
        V .*= head_r
    end

    # sphere of the electrodes: the unit sphere of the model, or fitted to the real
    # positions (an implausible fit, e.g. of a few electrodes on a small part of the head:
    # the center of the template)
    c = zeros(3)
    if frame === :head && length(ch) >= 4
        cf, rf = _fit_sphere(P[ch, :])
        (LinearAlgebra.norm(cf) < 0.3 && 0.7 < rf < 1.3) && (c = cf)
    end
    E = _topo3d_unit(P[ch, :] .- c')
    U = _topo3d_unit(V .- c')

    # spherical spline at the directions of the vertices
    vals = _sph_fit(E, s)(U)
    # coverage of the electrodes: angle to the nearest electrode, in the median angles
    # between neighbouring electrodes; the colors fade to gray from coverage to
    # coverage + 0.5 (smoothstep), the vertices beyond have no value
    w = ones(size(V, 1))
    if isfinite(coverage)
        G = E * E'
        G[LinearAlgebra.diagind(G)] .= -1
        spacing = median(acos.(clamp.(vec(maximum(G; dims = 2)), -1, 1)))
        dmin = acos.(clamp.(vec(maximum(U * E'; dims = 2)), -1, 1)) ./ spacing
        x = clamp.((coverage + 0.5 .- dmin) ./ 0.5, 0, 1)
        w = @. x^2 * (3 - 2x)
        vals[w .== 0] .= NaN
    end

    # color range
    if isnothing(crange)
        fv = Base.filter(isfinite, vals)
        isempty(fv) && (fv = Float64.(s))
        lo, hi = extrema(fv)
        if lo < 0 < hi
            mx = max(-lo, hi)
            crange = (-mx, mx)
        else
            crange = lo < hi ? (lo, hi) : (lo - 1, hi + 1)
        end
    end

    srf = NA.SURFACE(V, F; values = Dict(:topo => reshape(vals, :, 1)))
    fig = _plot_surface(
        srf;
        values = :topo,
        cmap = _palette(cmap; mono = mono),
        clim = crange,
        nan_color = :lightgray,
        weights = isfinite(coverage) ? w : nothing,
        cb = cb,
        cb_title = cb_title,
        cam = cam,
        title = title,
        gui = false,
    )
    ax = first(x for x in fig.content if x isa GLMakie.Axis3)

    # electrodes and labels on the scalp (labels just above the markers on the screen); bad
    # channels: red ×
    font_size = 14
    marker_size = length(ch) > 64 ? 6 : length(ch) > 32 ? 8 : 10
    if smarkers || slabels
        rows = setdiff(ch, bad)
        if !isempty(rows)
            Er = _topo3d_unit(P[rows, :] .- c')
            pos = _topo3d_on_scalp(V, U, Er, c)
            pts = GLMakie.Point3f.(eachrow(pos))
            # (spheres, radius in the units of the head: no anti-aliased edges, see
            # plot_locs3d())
            smarkers && GLMakie.meshscatter!(
                ax, pts;
                markersize = 0.003 * marker_size * head_r, color = :black,
            )
            slabels && GLMakie.text!(
                ax, GLMakie.Point3f.(eachrow(c' .+ (pos .- c') .* 1.1));
                text = string.(locs[rows, :label]), fontsize = font_size,
                align = (:center, :bottom),
                offset = (0, marker_size / 2),
            )
        end
    end
    brows = Base.filter(r -> all(isfinite, P[r, :]) && sum(abs2, P[r, :]) > 0, unique(bad))
    if !isempty(brows)
        Eb = _topo3d_unit(P[brows, :] .- c')
        pos = _topo3d_on_scalp(V, U, Eb, c)
        GLMakie.scatter!(
            ax, GLMakie.Point3f.(eachrow(pos));
            marker = :xcross, markersize = 2 * marker_size, color = :red,
        )
        slabels && GLMakie.text!(
            ax, GLMakie.Point3f.(eachrow(c' .+ (pos .- c') .* 1.1));
            text = string.(locs[brows, :label]), fontsize = font_size,
            align = (:center, :bottom),
            offset = (0, marker_size),
            color = :red,
        )
    end
    head_labels &&
        _draw_head_labels!(
            ax;
            font_size = font_size,
            scale = frame === :sphere ? head_r : 1.0,
            landmarks = lm,
        )

    if gui
        GLMakie.activate!(; title = "plot_topo3d()")
        _show_maximized(fig)
        return nothing
    end
    return fig
end

"""
    plot(obj, :topo3d; <keyword arguments>)

Plot a topographical map of EEG channel values on a 3D head (see `plot_topo3d(s; locs)`): the values at a time point (`tpos`), averaged over a time segment (`seg`), or external values (`data`).

With `file_name`, the maps of several time points (`tpos`, e.g. `0:0.01:0.5`) are saved as an animation. All frames have the same color range: `crange` or the range of the values at all time points (symmetric around 0 for values of both signs).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s) (EEG channels with locations)
- `data::Union{Nothing, AbstractVector, AbstractMatrix}=nothing`: external values: one value per channel, or a matrix (channels × values) averaged by `amethod`
- `tpos::Union{Nothing, Real, AbstractVector}=nothing`: time point in seconds (for averaged objects: time relative to the event in the averaged waveform); several time points: only for an animation (`file_name`)
- `seg::Union{Nothing, Tuple{Real, Real}}=nothing`: time segment in seconds, its values are averaged by `amethod` (for averaged objects: time relative to the event)
- `amethod::Symbol=:mean`: averaging method of `seg` and of matrix `data`: `:mean` or `:median`
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, bad channels are not used for the interpolation; bad channels are always marked with a red × (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `mesh::Union{Nothing, NeuroAnalyzer.SURFACE}=nothing`: scalp surface of the subject; `nothing`: the ICBM152 template scalp
- `landmarks::Union{Nothing, DataFrame}=nothing`: anatomical landmarks of `mesh`
- `frame::Symbol=:sphere`: coordinates of the locations: `:sphere` (spherical head model) or `:head` (head frame of the anatomical landmarks, in the unit of `locs_coord()`), see `plot_topo3d(s; locs)`; locations imported by `import_fiff()` are moved back to the head frame of the digitized landmarks automatically (see `locs_head_frame()`)
- `coverage::Real=0.5`: coverage of the electrodes, see `plot_topo3d(s; locs)`
- `cmap::Symbol=:bluesreds`: color map
- `mono::Bool=false`: if `true`, use a monochrome palette
- `crange::Union{Nothing, Tuple{Real, Real}}=nothing`: color range; `nothing`: symmetric around 0 for values of both signs, otherwise the range of the values
- `cb::Bool=true`: if `true`, show colorbar
- `cb_title::String="default"`: colorbar title; default: the unit of the channels
- `title::String="default"`: plot title; default: the time point or segment; animation: text before the time (`""`: no title)
- `smarkers::Bool=true`: if `true`, plot sensor markers on the scalp
- `slabels::Bool=true`: if `true`, plot sensor labels
- `head_labels::Bool=false`: if `true`, plot the labels of the landmarks (NAS, IN, LPA, RPA)
- `cam::Tuple{Real, Real}=(20, 45)`: camera position as (elevation, azimuth) in degrees
- `gui::Bool=true`: if `true`, keep window open and interactive
- `file_name::String=""`: save an animation of the time points `tpos` (one frame per time point) to this file (`.mp4`, `.mkv`, `.webm`, `.gif`); no window is shown
- `fps::Int64=10`: frames (time points) per second of the animation

# Returns

- `Union{Nothing, GLMakie.Figure}`: the plotted figure; `nothing` with `gui = true` (the figure is shown in the interactive window) or `file_name`

# See also

`plot_topo3d()`, `plot(obj, :topo)`, `plot_topo_grid()`

# Examples

```julia
plot(eeg, :topo3d; ch = "eeg", tpos = 1.5, gui = false)
# animation, 10 frames per second
plot(eeg, :topo3d; ch = "eeg", tpos = 1:0.02:3, file_name = "topo3d.mp4")
```
"""
function plot(obj::NA.NEURO, ::Val{:topo3d}; kwargs...)::Union{Nothing, GLMakie.Figure}
    return _plot_element_topo3d(obj; kwargs...)
end

function _plot_element_topo3d(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    data::Union{Nothing, AbstractVector, AbstractMatrix} = nothing,
    tpos::Union{Nothing, Real, AbstractVector} = nothing,
    seg::Union{Nothing, Tuple{Real, Real}} = nothing,
    amethod::Symbol = :mean,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    mesh::Union{Nothing, NA.SURFACE} = nothing,
    landmarks::Union{Nothing, DataFrame} = nothing,
    frame::Symbol = :sphere,
    coverage::Real = 0.5,
    cmap::Symbol = :bluesreds,
    mono::Bool = false,
    crange::Union{Nothing, Tuple{Real, Real}} = nothing,
    cb::Bool = true,
    cb_title::String = "default",
    title::String = "default",
    smarkers::Bool = true,
    slabels::Bool = true,
    head_labels::Bool = false,
    cam::Tuple{Real, Real} = (20, 45),
    gui::Bool = true,
    file_name::String = "",
    fps::Int64 = 10,
)::Union{Nothing, GLMakie.Figure}
    # validate
    _check_chtype(obj, "eeg")
    _check_var(frame, [:sphere, :head], "frame")
    _check_var(amethod, [:mean, :median], "amethod")
    count(!isnothing, (data, tpos, seg)) == 1 ||
        throw(ArgumentError("Give one of data, tpos or seg."))

    # animation: one frame per time point, common color range
    if !isempty(file_name)
        _check_animation(file_name, fps)
        tpos isa AbstractVector && length(tpos) > 1 ||
            throw(ArgumentError("An animation requires several time points (tpos)."))
        chi = get_channel(obj; ch = ch)
        isempty(chi) && throw(ArgumentError("No channels selected."))
        ts = _topo_values(obj, chi, tpos).t
        if isnothing(crange)
            crange = _topo_crange(
                obj, chi, tpos; exclude_bad_channels = exclude_bad_channels,
            )
            crange[1] < 0 < crange[2] && (crange = _tuple_max(crange))
        end
        _record_frames(length(ts), file_name, fps) do i
            return _plot_element_topo3d(
                obj;
                ch, exclude_bad_channels, mesh, landmarks, frame, coverage, cmap, mono,
                crange, cb, cb_title, smarkers, slabels, head_labels, cam,
                tpos = ts[i], title = _topo_frame_title(title, ts[i]), gui = false,
            )
        end
        return nothing
    end
    tpos isa AbstractVector && throw(
        ArgumentError(
            "Several time points (tpos) are only for an animation (file_name); give one.",
        ),
    )

    ch = get_channel(obj; ch = ch)
    ch = ch isa Integer ? [ch] : ch
    isempty(ch) && throw(ArgumentError("No channels selected."))
    all(==("eeg"), obj.header.recording[:channel_type][ch]) ||
        throw(ArgumentError("plot(obj, :topo3d) requires EEG channels."))
    _check_ch_locs(ch, labels(obj), obj.locs[!, :label])
    avg(x) = amethod === :mean ? vec(mean(x; dims = 2)) : vec(median(x; dims = 2))

    # values of the channels
    if !isnothing(data)
        v = ndims(data) == 2 ? avg(data) : collect(data)
        length(v) == length(ch) || throw(
            ArgumentError(
                "Number of data values ($(length(v))) must equal the number of channels ($(length(ch))).",
            ),
        )
        title == "default" && (title = "")
    else
        # averages: time relative to the event in the averaged waveform (epoch 1); otherwise
        # the time from the start of the recording
        is_avg = _is_avg(obj)
        tp = is_avg ? obj.epoch_time : obj.time_pts
        X =
            nepochs(obj) == 1 || is_avg ? obj.data[:, :, 1] :
            reshape(obj.data, size(obj.data, 1), size(obj.data, 2) * size(obj.data, 3))
        _r(x) = round(x; digits = 3)
        if !isnothing(tpos)
            tp[1] <= tpos <= tp[end] ||
                throw(ArgumentError("tpos must be in [$(tp[1]), $(tp[end])]."))
            i = vsearch(tpos, tp)
            v = X[ch, i]
            title == "default" && (title = "$(_r(tp[i])) s")
        else
            seg[1] <= seg[2] || throw(ArgumentError("seg[1] must be ≤ seg[2]."))
            (tp[1] <= seg[1] && seg[2] <= tp[end]) ||
                throw(ArgumentError("seg must be in [$(tp[1]), $(tp[end])]."))
            i1 = vsearch(seg[1], tp)
            i2 = vsearch(seg[2], tp)
            v = avg(X[ch, i1:i2])
            title == "default" && (title = "$(_r(tp[i1]))–$(_r(tp[i2])) s")
        end
    end
    if cb_title == "default"
        u = unique(obj.header.recording[:unit][ch])
        cb_title = length(u) == 1 && !isempty(u[1]) ? "[$(u[1])]" : ""
    end

    # locations of the channels: head frame (in their unit) or scaled to the unit sphere (the
    # whole montage, before selecting the channels)
    unit = nothing
    l_obj = obj.locs
    if frame === :head
        unit = locs_coord(obj).unit
        isempty(unit) && throw(
            ArgumentError(
                "The unit of the channel locations is unknown; set it with edit!(obj, :locs; unit = unit).",
            ),
        )
        # positions imported by import_fiff() (centered on the head sphere): back to the head
        # frame of the landmarks, see locs_head_frame()
        t = _locs_head_frame_t(obj)
        t isa Matrix && (l_obj = locs_transform(l_obj, t; unit = unit))
    else
        l_obj = _locs_unit(l_obj)
    end
    chs = intersect(l_obj[!, :label], labels(obj)[ch])
    locs = Base.filter(:label => in(chs), l_obj)

    # values in the order of the locations (matched by label); bad channels are marked, and
    # not used for the interpolation with exclude_bad_channels
    val = Dict(zip(labels(obj)[ch], v))
    v = [Float64(val[l]) for l in locs[!, :label]]
    bad_lbl = Set(labels(obj)[ch][obj.header.recording[:bad_channel][ch]])
    bad_rows = findall(in(bad_lbl), locs[!, :label])
    ch_rows =
        exclude_bad_channels ? setdiff(1:DataFrames.nrow(locs), bad_rows) :
        collect(1:DataFrames.nrow(locs))
    length(ch_rows) >= 3 ||
        throw(ArgumentError("plot(obj, :topo3d) requires ≥ 3 channels that are not bad."))

    return plot_topo3d(
        v[ch_rows];
        locs        = locs,
        ch          = ch_rows,
        bad         = bad_rows,
        mesh        = mesh,
        landmarks   = landmarks,
        frame       = frame,
        unit        = unit,
        coverage    = coverage,
        cmap        = cmap,
        mono        = mono,
        crange      = crange,
        cb          = cb,
        cb_title    = cb_title,
        title       = title,
        smarkers    = smarkers,
        slabels     = slabels,
        head_labels = head_labels,
        cam         = cam,
        gui         = gui,
    )
end
