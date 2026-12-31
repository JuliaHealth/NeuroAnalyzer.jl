export reference_ce
export reference_ce!
export reference_avg
export reference_avg!
export reference_a
export reference_a!
export reference_m
export reference_m!
export reference_plap
export reference_plap!
export reference_slap
export reference_slap!
export reference_custom
export reference_custom!
export reference_rest
export reference_rest!

# ------------------------------------------------------------------------------
# internal helpers
# ------------------------------------------------------------------------------

# indices (into obj.data) of EEG channels, in data order
function _eeg_ch_idx(obj::NA.NEURO)::Vector{Int64}
    ch = get_channel(obj; ch = get_channel(obj; type = "eeg"))
    isempty(ch) && throw(ArgumentError("OBJ does not contain EEG channels."))
    return ch
end

# channel locations for channels `ch`, row i corresponding to ch[i]
function _locs_ch_order(obj::NA.NEURO, ch::Vector{Int64})::DataFrame
    _has_locs(obj)
    _check_ch_locs(ch, labels(obj), obj.locs[!, :label])
    rows = _find_bylabel(obj.locs, labels(obj)[ch])
    length(rows) == length(ch) ||
        throw(ArgumentError("Could not match all channels to channel locations."))
    return obj.locs[rows, :]
end

# 2-D (topographic) electrode positions from polar coordinates, as used for plotting
function _locs_polar_xy(locs::DataFrame)::Tuple{Vector{Float64}, Vector{Float64}}
    r = Float64.(locs[!, :loc_radius])
    θ = Float64.(locs[!, :loc_theta])
    all(iszero, r) &&
        throw(
            ArgumentError(
                "Polar coordinates are not available, use locs_cart2pol() first.",
            ),
        )
    return r .* cosd.(θ), r .* sind.(θ)
end

# great-circle distances (radians) between electrode positions projected onto the unit sphere
function _locs_gc_dist(locs::DataFrame)::Matrix{Float64}
    xyz = hcat(
        Float64.(locs[!, :loc_x]),
        Float64.(locs[!, :loc_y]),
        Float64.(locs[!, :loc_z]),
    )
    r = sqrt.(sum(abs2, xyz; dims = 2))
    any(iszero, r) && throw(
        ArgumentError(
            "Some channels have no Cartesian coordinates, use locs_sph2cart() first.",
        ),
    )
    xyz ./= r
    n = size(xyz, 1)
    # atan(|a×b|, a⋅b) is exact for identical and nearby positions (acos(a⋅b) is not)
    return [
        atan(norm(cross(xyz[i, :], xyz[j, :])), dot(xyz[i, :], xyz[j, :])) for
        i = 1:n, j = 1:n
    ]
end

# inverse-distance weights; zero/non-finite distances get weight 0 (excluded)
function _inv_dist_weights(d::AbstractMatrix{Float64})::Matrix{Float64}
    return [(isfinite(x) && x > 0) ? 1 / x : 0.0 for x in d]
end

# column-wise weighted median of X (rows = channels, columns = samples), weights w > 0;
# when the cumulative weight hits exactly half, the two middle values are averaged
# (so equal weights reproduce the ordinary median)
function _wmedian_cols(
    X::AbstractMatrix{Float64},
    w::AbstractVector{Float64},
)::Vector{Float64}
    k, n = size(X)
    length(w) == k || throw(ArgumentError("Length of weights must equal number of rows."))
    out = Vector{Float64}(undef, n)
    v, wv = zeros(k), zeros(k)
    @inbounds for j = 1:n
        for i = 1:k
            v[i] = X[i, j]
            wv[i] = w[i]
        end
        out[j] = _wmedian!(v, wv)
    end
    return out
end

# weighted median of `v` with the weights `w` (see _wmedian_cols()); both are sorted by `v`
function _wmedian!(v::AbstractVector{Float64}, w::AbstractVector{Float64})::Float64
    k = length(v)
    if k <= 64
        # insertion sort: the fastest for short vectors, without allocations
        @inbounds for i = 2:k
            x, y = v[i], w[i]
            j = i - 1
            while j >= 1 && isless(x, v[j])
                v[j + 1], w[j + 1] = v[j], w[j]
                j -= 1
            end
            v[j + 1], w[j + 1] = x, y
        end
    else
        p = sortperm(v)
        v .= v[p]
        w .= w[p]
    end
    half = sum(w) / 2
    tol = k * eps(half)
    c = 0.0
    @inbounds for m = 1:k
        c += w[m]
        c >= half - tol &&
            return (abs(c - half) <= tol && m < k) ? (v[m] + v[m + 1]) / 2 : v[m]
    end
    return NaN
end

function _copy_into!(obj::NA.NEURO, obj_tmp::NA.NEURO)::Nothing
    obj.data = obj_tmp.data
    obj.header = obj_tmp.header
    obj.history = obj_tmp.history
    obj.locs = obj_tmp.locs
    return nothing
end

"""
    reference_ce(obj; <keyword arguments>)

Re-reference EEG channels to a common electrode or the average of multiple electrodes. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`
- `ch::Union{String, Vector{String}, Regex}`: reference channel name(s); if multiple channels are given their mean (or median) is used as the reference
- `med::Bool=false`: if `true`, use median instead of mean for multi-channel reference

# Returns

- `NeuroAnalyzer.NEURO`: new object with re-referenced EEG channels

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`), e.g. `"common (Cz)"`.
- Reference channels that are EEG channels are re-referenced too; with a single reference electrode that channel becomes flat (zero).

# See also

`reference_a()`, `reference_m()`, `reference_avg()`, `reference_rest()`

# Examples

```julia
eeg = reference_ce(eeg; ch = "Cz")
eeg = reference_ce(eeg; ch = ["A1", "A2"])
```
"""
function reference_ce(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    med::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_ce!(obj_new; ch = ch, med = med)

    return obj_new
end

"""
    reference_ce!(obj; <keyword arguments>)

Re-reference EEG channels to a common electrode or the average of multiple electrodes in-place. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: reference channel name(s); if multiple channels are given their mean (or median) is used as the reference
- `med::Bool=false`: if `true`, use median instead of mean for multi-channel reference

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`), e.g. `"common (Cz)"`.
- Reference channels that are EEG channels are re-referenced too; with a single reference electrode that channel becomes flat (zero).

# See also

`reference_a()`, `reference_m()`, `reference_avg()`, `reference_rest()`

# Examples

```julia
reference_ce!(eeg; ch = "Cz")
reference_ce!(eeg; ch = ["A1", "A2"])
```
"""
function reference_ce!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    med::Bool = false,
)::Nothing
    # validate
    _check_chtype(obj, "eeg")

    # reference channel indices
    ch == "" && throw(ArgumentError("No reference channels selected."))
    ref_ch_idx = get_channel(obj; ch = ch)
    isempty(ref_ch_idx) && throw(ArgumentError("No reference channels selected."))
    single = length(ref_ch_idx) == 1

    # channels to re-reference
    sig_ch_idx = _eeg_ch_idx(obj)
    ep_n = nepochs(obj)

    # the reference is the same for all channels within an epoch; samples are processed in
    # blocks, so that continuous (single-epoch) data are also processed in parallel
    blocks = _sample_blocks(size(obj.data, 2), ep_n)
    Threads.@threads for idx in CartesianIndices((length(blocks), ep_n))
        t = blocks[idx[1]]
        ep_idx = idx[2]
        # a copy: the reference channel may itself be re-referenced below
        ref = if single
            obj.data[ref_ch_idx[1], t, ep_idx]
        else
            src = @view obj.data[ref_ch_idx, t, ep_idx]
            med ? vec(median(src; dims = 1)) : vec(mean(src; dims = 1))
        end
        for s_ch in sig_ch_idx
            @views obj.data[s_ch, t, ep_idx] .-= ref
        end
    end

    ref_lbl = labels(obj)[ref_ch_idx]
    obj.header.recording[:reference] = if single
        "common ($(ref_lbl[1]))"
    else
        "common ($(Base.join(ref_lbl, ", ")) $(med ? "median" : "averaged"))"
    end
    _history!(obj, "reference_ce", (; ch, med))

    return nothing
end

"""
    reference_avg(obj; <keyword arguments>)

Re-reference EEG channels to the common average reference (CAR). Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`
- `exclude_fpo::Bool=false`: exclude Fp1, Fp2 (due to eye blinks), O1, O2 (due to head movements) from the CAR calculation
- `exclude_current::Bool=false`: exclude the current channel from its own CAR calculation
- `average::Bool=true`: subtract the mean (or median) reference; if `false`, subtract the sum
- `med::Bool=false`: use median instead of mean (weighted median when `weighted=true`); ignored when `average=false`
- `weighted::Bool=false`: weight reference channels by inverse planar distance in the 2-D topographic (polar) projection of electrode positions (requires polar channel locations)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used for the CAR calculation, but they are re-referenced as well (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `NeuroAnalyzer.NEURO`: new object with re-referenced EEG channels

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- Weighted reference: `Σ wᵢxᵢ / Σ wᵢ` with `wᵢ = 1/dᵢ`; with `average=false` this is multiplied by the number of reference channels (weighted analogue of the sum).
- With `weighted=true` the current channel (distance 0) and co-located channels always get weight 0.
- A bad channel affects the reference of all channels: interpolate the bad channels before, or use `exclude_bad_channels = true`.

# See also

`reference_ce()`, `reference_rest()`, `reference_custom()`, `sphinterpolate_channel()`

# Examples

```julia
eeg = reference_avg(eeg; exclude_bad_channels = true)
```
"""
function reference_avg(
    obj::NA.NEURO;
    exclude_fpo::Bool = false,
    exclude_current::Bool = false,
    average::Bool = true,
    med::Bool = false,
    weighted::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_avg!(
        obj_new;
        exclude_fpo = exclude_fpo,
        exclude_current = exclude_current,
        average = average,
        med = med,
        weighted = weighted,
        exclude_bad_channels = exclude_bad_channels,
    )

    return obj_new
end

"""
    reference_avg!(obj; <keyword arguments>)

Re-reference EEG channels to the common average reference (CAR) in-place. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`; modified in-place
- `exclude_fpo::Bool=false`: exclude Fp1, Fp2 (due to eye blinks), O1, O2 (due to head movements) from the CAR calculation
- `exclude_current::Bool=false`: exclude the current channel from its own CAR calculation
- `average::Bool=true`: subtract the mean (or median) reference; if `false`, subtract the sum
- `med::Bool=false`: use median instead of mean (weighted median when `weighted=true`); ignored when `average=false`
- `weighted::Bool=false`: weight reference channels by inverse planar distance in the 2-D topographic (polar) projection of electrode positions (requires polar channel locations)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used for the CAR calculation, but they are re-referenced as well (default: the `exclude_bad_channels` preference, see `set_exclude_bad_channels()`)

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- Weighted reference: `Σ wᵢxᵢ / Σ wᵢ` with `wᵢ = 1/dᵢ`; with `average=false` this is multiplied by the number of reference channels (weighted analogue of the sum).
- With `weighted=true` the current channel (distance 0) and co-located channels always get weight 0.
- A bad channel affects the reference of all channels: interpolate the bad channels before, or use `exclude_bad_channels = true`.

# See also

`reference_ce()`, `reference_rest()`, `reference_custom()`, `sphinterpolate_channel()`

# Examples

```julia
reference_avg!(eeg; exclude_bad_channels = true)
```
"""
function reference_avg!(
    obj::NA.NEURO;
    exclude_fpo::Bool = false,
    exclude_current::Bool = false,
    average::Bool = true,
    med::Bool = false,
    weighted::Bool = false,
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::Nothing
    # validate
    _check_chtype(obj, "eeg")

    # channels that will be referenced
    sig_ch_idx = _eeg_ch_idx(obj)
    sig_lbl = labels(obj)[sig_ch_idx]
    ch_n = length(sig_ch_idx)
    ep_n = nepochs(obj)

    # rows (positions within sig_ch_idx) of the channels not used for the reference:
    # bad channels and Fp/O channels (both optional)
    ex_rows =
        exclude_bad_channels ? findall(obj.header.recording[:bad_channel][sig_ch_idx]) :
        Int64[]
    if exclude_fpo
        l = lowercase.(sig_lbl)
        for lbl in ("fp1", "fp2", "o1", "o2")
            i = findfirst(isequal(lbl), l)
            !isnothing(i) && push!(ex_rows, i)
        end
    end

    # inverse-distance weight matrix (row i: weights for channel i)
    W = Matrix{Float64}(undef, 0, 0)
    if weighted
        x, y = _locs_polar_xy(_locs_ch_order(obj, sig_ch_idx))
        d = [hypot(x[i] - x[j], y[i] - y[j]) for i = 1:ch_n, j = 1:ch_n]
        W = _inv_dist_weights(d)
    end

    # reference rows per channel (do not depend on epoch)
    ref_rows = Vector{Vector{Int64}}(undef, ch_n)
    for i = 1:ch_n
        rr = setdiff(1:ch_n, exclude_current ? vcat(ex_rows, i) : ex_rows)
        weighted && (rr = Base.filter(j -> W[i, j] > 0, rr))
        isempty(rr) && throw(
            ArgumentError("No reference channels left for $(sig_lbl[i]) after exclusions."),
        )
        ref_rows[i] = rr
    end
    # same reference for all channels → compute once per epoch
    shared = !weighted && !exclude_current

    _ref(X) =
        average ? (med ? vec(median(X; dims = 1)) : vec(mean(X; dims = 1))) :
        vec(sum(X; dims = 1))

    # samples are processed in blocks (parallel also for continuous, single-epoch data)
    blocks = _sample_blocks(epoch_len(obj), ep_n)
    Threads.@threads for idx in CartesianIndices((length(blocks), ep_n))
        t = blocks[idx[1]]
        ep_idx = idx[2]
        # original signals of the block (the data are modified in place)
        src = obj.data[sig_ch_idx, t, ep_idx]
        ref_shared = shared ? _ref(@view src[ref_rows[1], :]) : nothing
        for i = 1:ch_n
            ref = if shared
                ref_shared
            elseif weighted
                rr = ref_rows[i]
                w = W[i, rr]
                X = @view src[rr, :]
                if average && med
                    _wmedian_cols(X, w)
                else
                    r = vec(w' * X) ./ sum(w)
                    average ? r : r .* length(rr)
                end
            else
                _ref(@view src[ref_rows[i], :])
            end
            @views obj.data[sig_ch_idx[i], t, ep_idx] .= src[i, :] .- ref
        end
    end

    # med is ignored when average=false; the options are given in parentheses, e.g.
    # "average (weighted; without Fp1, Fp2)"
    opt = String[]
    weighted && push!(opt, "weighted")
    exclude_current && push!(opt, "without the current channel")
    isempty(ex_rows) || push!(opt, "without $(join(sig_lbl[sort(unique(ex_rows))], ", "))")
    obj.header.recording[:reference] =
        (average ? (med ? "median" : "average") : "sum") *
        (isempty(opt) ? "" : " ($(join(opt, "; ")))")
    _history!(
        obj,
        "reference_avg",
        (; exclude_fpo, exclude_current, average, med, weighted, exclude_bad_channels),
    )

    return nothing
end

# ------------------------------------------------------------------------------
# internal helper: auricular/mastoid reference, shared by reference_a and reference_m
# ------------------------------------------------------------------------------
function _reference_paired!(
    obj::NA.NEURO,
    r1::String,
    r2::String,
    type::Symbol,
    name::String,
)::Nothing
    # validate
    _check_chtype(obj, "eeg")
    _check_var(type, [:l, :i, :c], "type")
    r1 in labels(obj) || throw(ArgumentError("OBJ does not contain $r1 channel."))
    r2 in labels(obj) || throw(ArgumentError("OBJ does not contain $r2 channel."))

    ch = _eeg_ch_idx(obj)
    lbl = labels(obj)[ch]
    ch_n = length(ch)
    ep_n = nepochs(obj)
    i1 = get_channel(obj; ch = r1)[1]
    i2 = get_channel(obj; ch = r2)[1]

    # reference per row of `ch`: 0 = linked, 1 = r1, 2 = r2
    assign = zeros(Int64, ch_n)
    if type !== :l
        rows_of = p -> findall(in(Set(channel_pick(obj; pick = p))), lbl)
        assign .= -1
        assign[rows_of(:central)] .= 0
        assign[rows_of(:left)] .= type === :i ? 1 : 2
        assign[rows_of(:right)] .= type === :i ? 2 : 1
        unc = findall(==(-1), assign)
        if !isempty(unc)
            _warn(
                "Channels not classified as left/central/right, using linked reference: $(Base.join(lbl[unc], ", ")).",
            )
            assign[unc] .= 0
        end
    end

    s_ref = similar(obj.data, ch_n, size(obj.data, 2), ep_n)
    # samples are processed in blocks (parallel also for continuous, single-epoch data)
    blocks = _sample_blocks(size(obj.data, 2), ep_n)
    Threads.@threads for idx in CartesianIndices((length(blocks), ep_n))
        t = blocks[idx[1]]
        ep_idx = idx[2]
        a = @view obj.data[i1, t, ep_idx]
        b = @view obj.data[i2, t, ep_idx]
        linked = (a .+ b) ./ 2
        for i = 1:ch_n
            ref = assign[i] == 0 ? linked : (assign[i] == 1 ? a : b)
            @views s_ref[i, t, ep_idx] .= obj.data[ch[i], t, ep_idx] .- ref
        end
    end

    obj.data[ch, :, :] = s_ref
    # with the channels that have the linked reference, e.g. "auricular (ipsilateral; linked: Fz, Cz)"
    linked_lbl = type === :l ? String[] : lbl[assign .== 0]
    obj.header.recording[:reference] =
        "$name (" *
        Dict(:l => "linked", :i => "ipsilateral", :c => "contralateral")[type] *
        (isempty(linked_lbl) ? "" : "; linked: $(join(linked_lbl, ", "))") * ")"

    return nothing
end

# out-of-place version of _reference_paired!()
function _reference_paired(
    obj::NA.NEURO,
    r1::String,
    r2::String,
    type::Symbol,
    name::String,
)::NA.NEURO
    obj_new = deepcopy(obj)
    _reference_paired!(obj_new, r1, r2, type, name)

    return obj_new
end

"""
    reference_a(obj; <keyword arguments>)

Re-reference EEG channels to auricular electrodes (A1, A2). Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must contain A1 and A2 channels; must be of type `"eeg"`
- `type::Symbol=:l`: reference type:
    - `:l`: linked - average of A1 and A2
    - `:i`: ipsilateral - A1 for left channels, A2 for right channels
    - `:c`: contralateral - A2 for left channels, A1 for right channels
- `med::Bool=false`: kept for API compatibility; has no effect (the median of two electrodes equals their mean)

# Returns

- `NeuroAnalyzer.NEURO`: new re-referenced object

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- For `:i`/`:c`, midline channels and channels not classified as left/right use the linked reference (a warning lists the unclassified ones).

# See also

`reference_m()`, `reference_ce()`, `reference_avg()`, `reference_rest()`

# Examples

```julia
eeg = reference_a(eeg; type = :i)
```
"""
function reference_a(
    obj::NA.NEURO;
    type::Symbol = :l,
    med::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_a!(obj_new; type = type, med = med)

    return obj_new
end

"""
    reference_a!(obj; <keyword arguments>)

Re-reference EEG channels to auricular electrodes (A1, A2) in-place. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must contain A1 and A2 channels; must be of type `"eeg"`; modified in-place
- `type::Symbol=:l`: reference type:
    - `:l`: linked - average of A1 and A2
    - `:i`: ipsilateral - A1 for left channels, A2 for right channels
    - `:c`: contralateral - A2 for left channels, A1 for right channels
- `med::Bool=false`: kept for API compatibility; has no effect (the median of two electrodes equals their mean)

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- For `:i`/`:c`, midline channels and channels not classified as left/right use the linked reference (a warning lists the unclassified ones).

# See also

`reference_m()`, `reference_ce()`, `reference_avg()`, `reference_rest()`

# Examples

```julia
reference_a!(eeg; type = :i)
```
"""
function reference_a!(
    obj::NA.NEURO;
    type::Symbol = :l,
    med::Bool = false,
)::Nothing
    _reference_paired!(obj, "A1", "A2", type, "auricular")
    _history!(obj, "reference_a", (; type, med))

    return nothing
end

"""
    reference_m(obj; <keyword arguments>)

Re-reference EEG channels to mastoid electrodes (M1, M2). Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must contain M1 and M2 channels; must be of type `"eeg"`
- `type::Symbol=:l`: reference type:
    - `:l`: linked - average of M1 and M2
    - `:i`: ipsilateral - M1 for left channels, M2 for right channels
    - `:c`: contralateral - M2 for left channels, M1 for right channels
- `med::Bool=false`: kept for API compatibility; has no effect (the median of two electrodes equals their mean)

# Returns

- `NeuroAnalyzer.NEURO`: new re-referenced object

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- For `:i`/`:c`, midline channels and channels not classified as left/right use the linked reference (a warning lists the unclassified ones).

# See also

`reference_a()`, `reference_ce()`, `reference_avg()`, `reference_rest()`
"""
function reference_m(
    obj::NA.NEURO;
    type::Symbol = :l,
    med::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_m!(obj_new; type = type, med = med)

    return obj_new
end

"""
    reference_m!(obj; <keyword arguments>)

Re-reference EEG channels to mastoid electrodes (M1, M2) in-place. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must contain M1 and M2 channels; must be of type `"eeg"`; modified in-place
- `type::Symbol=:l`: reference type:
    - `:l`: linked - average of M1 and M2
    - `:i`: ipsilateral - M1 for left channels, M2 for right channels
    - `:c`: contralateral - M2 for left channels, M1 for right channels
- `med::Bool=false`: kept for API compatibility; has no effect (the median of two electrodes equals their mean)

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- For `:i`/`:c`, midline channels and channels not classified as left/right use the linked reference (a warning lists the unclassified ones).

# See also

`reference_a()`, `reference_ce()`, `reference_avg()`, `reference_rest()`
"""
function reference_m!(
    obj::NA.NEURO;
    type::Symbol = :l,
    med::Bool = false,
)::Nothing
    _reference_paired!(obj, "M1", "M2", type, "mastoid")
    _history!(obj, "reference_m", (; type, med))

    return nothing
end

# ------------------------------------------------------------------------------
# internal helper: Laplacian neighbours
# small: the nn nearest electrodes
# large: for each of the nn nearest electrodes j, the electrode closest to the
# point twice as far in the same direction (p_i + 2(p_j - p_i), on the sphere
# projected back onto it); it must lie farther than j and within 45° of the
# direction of j; directions without such an electrode are skipped
# ------------------------------------------------------------------------------
function _laplacian_neighbours(
    locs::DataFrame;
    nn::Int64,
    large::Bool,
    spherical::Bool,
    lbl::Vector{String},
)::Tuple{Matrix{Float64}, Vector{Vector{Int64}}}
    ch_n = DataFrames.nrow(locs)
    if spherical
        d = _locs_gc_dist(locs)
        p = hcat(
            Float64.(locs[!, :loc_x]),
            Float64.(locs[!, :loc_y]),
            Float64.(locs[!, :loc_z]),
        )
        p ./= sqrt.(sum(abs2, p; dims = 2))
    else
        x, y = _locs_polar_xy(locs)
        p = hcat(x, y)
        d = [hypot(x[i] - x[j], y[i] - y[j]) for i = 1:ch_n, j = 1:ch_n]
    end
    # eliminate auto-referencing (and co-located electrodes)
    for i = 1:ch_n
        d[i, i] = Inf
    end
    d[d .== 0] .= Inf

    nn_idx = Vector{Vector{Int64}}(undef, ch_n)
    for i = 1:ch_n
        nb = sortperm(d[i, :])[1:nn]
        any(isinf, d[i, nb]) && throw(
            ArgumentError(
                "Channel $(lbl[i]) has fewer than $nn neighbours at distinct locations.",
            ),
        )
        nn_idx[i] = nb
    end
    large || return d, nn_idx

    # direction from i to k (in the tangent plane at i for the sphere)
    function _dir(i::Int64, k::Int64)::Vector{Float64}
        v = p[k, :] .- p[i, :]
        spherical && (v .-= dot(v, p[i, :]) .* p[i, :])
        return v ./ norm(v)
    end
    lnn_idx = Vector{Vector{Int64}}(undef, ch_n)
    for i = 1:ch_n
        sel = Int64[]
        for j in nn_idx[i]
            q = p[i, :] .+ 2 .* (p[j, :] .- p[i, :])
            spherical && (q ./= norm(q))
            vj = _dir(i, j)
            best = 0
            best_d = Inf
            for k = 1:ch_n
                (k == i || k in nn_idx[i] || !isfinite(d[i, k]) || d[i, k] <= d[i, j]) &&
                    continue
                dot(_dir(i, k), vj) < cosd(45) && continue
                dk = norm(p[k, :] .- q)
                dk < best_d && ((best, best_d) = (k, dk))
            end
            best > 0 && !(best in sel) && push!(sel, best)
        end
        isempty(sel) && throw(
            ArgumentError("Channel $(lbl[i]) has no large Laplacian neighbours."),
        )
        lnn_idx[i] = sel
    end
    return d, lnn_idx
end

# ------------------------------------------------------------------------------
# internal helper: shared Laplacian core
# used by both reference_plap and reference_slap
# ------------------------------------------------------------------------------
function _laplacian_reference(
    obj::NA.NEURO;
    nn::Int64,
    weighted::Bool,
    med::Bool,
    spherical::Bool,
    large::Bool = false,
)::Tuple{Vector{Int64}, Array{Float64, 3}}
    # validate
    _check_chtype(obj, "eeg")

    ch = _eeg_ch_idx(obj)
    ch_n = length(ch)
    ep_n = nepochs(obj)
    nn >= 1 || throw(ArgumentError("nn must be ≥ 1."))
    nn <= ch_n - 1 || throw(ArgumentError("nn must be ≤ $(ch_n - 1)."))

    # locations in channel order
    locs = _locs_ch_order(obj, ch)
    d, nn_idx = _laplacian_neighbours(
        locs;
        nn = nn,
        large = large,
        spherical = spherical,
        lbl = labels(obj)[ch],
    )
    W = weighted ? [1 ./ d[i, nn_idx[i]] for i = 1:ch_n] : Vector{Vector{Float64}}()

    s_ref = similar(obj.data, ch_n, size(obj.data, 2), ep_n)
    # samples are processed in blocks (parallel also for continuous, single-epoch data)
    blocks = _sample_blocks(size(obj.data, 2), ep_n)
    Threads.@threads for idx in CartesianIndices((length(blocks), ep_n))
        t = blocks[idx[1]]
        ep_idx = idx[2]
        for i = 1:ch_n
            X = @view obj.data[ch[nn_idx[i]], t, ep_idx]
            ref = if weighted
                med ? _wmedian_cols(X, W[i]) : vec(W[i]' * X) ./ sum(W[i])
            else
                med ? vec(median(X; dims = 1)) : vec(mean(X; dims = 1))
            end
            @views s_ref[i, t, ep_idx] .= obj.data[ch[i], t, ep_idx] .- ref
        end
    end
    return ch, s_ref
end

# header name for Laplacian references, e.g. "weighted planar Laplacian (median, 4)",
# "large spherical Laplacian (4)"
_lap_name(kind::String, nn::Int64, weighted::Bool, med::Bool, large::Bool = false)::String =
    (weighted ? "weighted " : "") *
    (large ? "large " : "") *
    "$kind Laplacian (" *
    (med ? "median, " : "") *
    "$nn)"

"""
    reference_plap(obj; <keyword arguments>)

Re-reference EEG channels using the planar Laplacian. Neighbours and distances are calculated in the 2-D topographic (polar) projection of electrode positions, as used for plotting. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must have channel locations (polar coordinates); must be of type `"eeg"`
- `nn::Int64=4`: number of nearest-neighbour electrodes; must satisfy `1 ≤ nn ≤ nch-1`
- `large::Bool=false`: if `true`, use the large Laplacian: the next-nearest electrodes, about twice as far in the directions of the `nn` nearest neighbours (e.g. F3, Cz, T7 and P3 for C3 in a 10-10 montage); edge electrodes may have fewer than `nn` of them
- `weighted::Bool=false`: weight neighbours by inverse distance (`Σ wᵢxᵢ / Σ wᵢ`, `wᵢ = 1/dᵢ`)
- `med::Bool=false`: use median instead of mean (weighted median when `weighted=true`)

# Returns

- `NeuroAnalyzer.NEURO`: new re-referenced object

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).

# See also

`reference_slap()`, `csd()`
"""
function reference_plap(
    obj::NA.NEURO;
    nn::Int64 = 4,
    large::Bool = false,
    weighted::Bool = false,
    med::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_plap!(obj_new; nn = nn, large = large, weighted = weighted, med = med)

    return obj_new
end

"""
    reference_plap!(obj; <keyword arguments>)

Re-reference EEG channels using the planar Laplacian in-place. Neighbours and distances are calculated in the 2-D topographic (polar) projection of electrode positions, as used for plotting. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must have channel locations (polar coordinates); must be of type `"eeg"`; modified in-place
- `nn::Int64=4`: number of nearest-neighbour electrodes; must satisfy `1 ≤ nn ≤ nch-1`
- `large::Bool=false`: if `true`, use the large Laplacian: the next-nearest electrodes, about twice as far in the directions of the `nn` nearest neighbours (e.g. F3, Cz, T7 and P3 for C3 in a 10-10 montage); edge electrodes may have fewer than `nn` of them
- `weighted::Bool=false`: weight neighbours by inverse distance (`Σ wᵢxᵢ / Σ wᵢ`, `wᵢ = 1/dᵢ`)
- `med::Bool=false`: use median instead of mean (weighted median when `weighted=true`)

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).

# See also

`reference_slap()`, `csd()`
"""
function reference_plap!(
    obj::NA.NEURO;
    nn::Int64 = 4,
    large::Bool = false,
    weighted::Bool = false,
    med::Bool = false,
)::Nothing
    ch, s_ref =
        _laplacian_reference(
            obj;
            nn = nn,
            large = large,
            weighted = weighted,
            med = med,
            spherical = false,
        )

    obj.data[ch, :, :] = s_ref
    obj.header.recording[:reference] = _lap_name("planar", nn, weighted, med, large)
    _history!(obj, "reference_plap", (; nn, large, weighted, med))

    return nothing
end

"""
    reference_slap(obj; <keyword arguments>)

Re-reference EEG channels using the spherical Laplacian. Neighbours and distances are calculated as great-circle distances between electrode positions projected onto the unit sphere. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must have channel locations (Cartesian coordinates); must be of type `"eeg"`
- `nn::Int64=4`: number of nearest-neighbour electrodes; must satisfy `1 ≤ nn ≤ nch-1`
- `large::Bool=false`: if `true`, use the large Laplacian: the next-nearest electrodes, about twice as far in the directions of the `nn` nearest neighbours (e.g. F3, Cz, T7 and P3 for C3 in a 10-10 montage); edge electrodes may have fewer than `nn` of them
- `weighted::Bool=false`: weight neighbours by inverse distance (`Σ wᵢxᵢ / Σ wᵢ`, `wᵢ = 1/dᵢ`)
- `med::Bool=false`: use median instead of mean (weighted median when `weighted=true`)

# Returns

- `NeuroAnalyzer.NEURO`: new re-referenced object

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).

# See also

`reference_plap()`, `csd()`
"""
function reference_slap(
    obj::NA.NEURO;
    nn::Int64 = 4,
    large::Bool = false,
    weighted::Bool = false,
    med::Bool = false,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_slap!(obj_new; nn = nn, large = large, weighted = weighted, med = med)

    return obj_new
end

"""
    reference_slap!(obj; <keyword arguments>)

Re-reference EEG channels using the spherical Laplacian in-place. Neighbours and distances are calculated as great-circle distances between electrode positions projected onto the unit sphere. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must have channel locations (Cartesian coordinates); must be of type `"eeg"`; modified in-place
- `nn::Int64=4`: number of nearest-neighbour electrodes; must satisfy `1 ≤ nn ≤ nch-1`
- `large::Bool=false`: if `true`, use the large Laplacian: the next-nearest electrodes, about twice as far in the directions of the `nn` nearest neighbours (e.g. F3, Cz, T7 and P3 for C3 in a 10-10 montage); edge electrodes may have fewer than `nn` of them
- `weighted::Bool=false`: weight neighbours by inverse distance (`Σ wᵢxᵢ / Σ wᵢ`, `wᵢ = 1/dᵢ`)
- `med::Bool=false`: use median instead of mean (weighted median when `weighted=true`)

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).

# See also

`reference_plap()`, `csd()`
"""
function reference_slap!(
    obj::NA.NEURO;
    nn::Int64 = 4,
    large::Bool = false,
    weighted::Bool = false,
    med::Bool = false,
)::Nothing
    ch, s_ref =
        _laplacian_reference(
            obj;
            nn = nn,
            large = large,
            weighted = weighted,
            med = med,
            spherical = true,
        )

    obj.data[ch, :, :] = s_ref
    obj.header.recording[:reference] = _lap_name("spherical", nn, weighted, med, large)
    _history!(obj, "reference_slap", (; nn, large, weighted, med))

    return nothing
end

# ------------------------------------------------------------------------------
# REST (reference electrode standardization technique)
# ------------------------------------------------------------------------------

# n points spread evenly over the unit sphere (Fibonacci lattice)
function _fibonacci_sphere(n::Int64)::Matrix{Float64}
    ϕ = (1 + sqrt(5)) / 2
    P = zeros(n, 3)
    for k = 1:n
        z = 1 - 2 * (k - 0.5) / n
        r = sqrt(1 - z^2)
        a = 2π * k / ϕ
        P[k, :] = [r * cos(a), r * sin(a), z]
    end
    return P
end

# REST transformation matrix T (nch × nch): V_rest = T ⋅ V, for unit vectors U toward the electrodes
function _rest_matrix(
    U::AbstractMatrix{Float64};
    ndip::Int64,
    rdip::Real,
    model::Symbol,
    nmax::Int64 = 400,
)::Matrix{Float64}
    nch = size(U, 1)
    # three-shell head model (brain, skull, scalp) of Yao (2001), conductivity ratio 1:1/80:1
    g =
        model === :shell3 ?
        _shell_factors([0.87, 0.92, 1.0], [0.33, 0.33 / 80, 0.33], nmax) : nothing
    # equivalent sources: layer of dipoles (3 orientations each) on a sphere inside the brain
    D = _fibonacci_sphere(ndip) .* rdip
    G = zeros(nch, 3 * ndip)
    Threads.@threads for k = 1:ndip
        G[:, (3k - 2):(3k)] = _leadfield(@view(D[k, :]), U, 1.0, 0.33; nmax = nmax, g = g)
    end
    H = _avgref(nch)
    # the average-referenced lead field has rank nch - 1 (common mode is lost); drop the null space
    return G * pinv(H * G; rtol = 1e-6) * H
end

"""
    reference_rest(obj; <keyword arguments>)

Re-reference EEG channels using the reference electrode standardization technique (REST). REST estimates the potentials referenced to a point at infinity (zero potential): the recorded potentials are explained by an equivalent layer of dipoles inside the head, whose potentials are then calculated without a reference. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must have channel locations (Cartesian coordinates) for all EEG channels; must be of type `"eeg"`
- `ndip::Int64=3000`: number of dipoles of the equivalent source layer
- `rdip::Real=0.85`: radius of the equivalent source layer (fraction of the head radius); must be in `(0, 0.87)` (inside the brain) for `model = :shell3` and in `(0, 1)` for `model = :sphere`
- `model::Symbol=:shell3`: head model:
    - `:shell3`: three concentric spheres (brain, skull, scalp; radii 0.87, 0.92, 1.0; conductivity ratio 1:1/80:1)
    - `:sphere`: homogeneous sphere

# Returns

- `NeuroAnalyzer.NEURO`: new object with re-referenced EEG channels

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- The recording reference must be common to all EEG channels (e.g. a physical, common electrode, linked ears/mastoids or average reference); REST is not valid for bipolar or Laplacian montages.
- Electrode positions are projected onto the unit sphere centered at the origin of the channel locations coordinate system; their units do not matter.
- Like the average reference, REST uses all EEG channels: remove or interpolate bad channels first.
- With good electrode coverage of the head the result is close to the average reference; the difference is larger for sparse (e.g. 10-20) montages.

# See also

`reference_avg()`, `reference_ce()`

# References

1. Yao D. A method to standardize a reference of scalp EEG recordings to a point at infinity. Physiological Measurement. 2001;22(4):693–711.
2. Yao D, Qin Y, Hu S, Dong L, Bringas Vega ML, Valdés Sosa PA. Which reference should we use for EEG and ERP practice? Brain Topography. 2019;32(4):530–549.
"""
function reference_rest(
    obj::NA.NEURO;
    ndip::Int64 = 3000,
    rdip::Real = 0.85,
    model::Symbol = :shell3,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_rest!(obj_new; ndip = ndip, rdip = rdip, model = model)

    return obj_new
end

"""
    reference_rest!(obj; <keyword arguments>)

Re-reference EEG channels using the reference electrode standardization technique (REST) in-place. REST estimates the potentials referenced to a point at infinity (zero potential): the recorded potentials are explained by an equivalent layer of dipoles inside the head, whose potentials are then calculated without a reference. Only EEG-type channels are modified.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must have channel locations (Cartesian coordinates) for all EEG channels; must be of type `"eeg"`; modified in-place
- `ndip::Int64=3000`: number of dipoles of the equivalent source layer
- `rdip::Real=0.85`: radius of the equivalent source layer (fraction of the head radius); must be in `(0, 0.87)` (inside the brain) for `model = :shell3` and in `(0, 1)` for `model = :sphere`
- `model::Symbol=:shell3`: head model:
    - `:shell3`: three concentric spheres (brain, skull, scalp; radii 0.87, 0.92, 1.0; conductivity ratio 1:1/80:1)
    - `:sphere`: homogeneous sphere

# Returns

- `Nothing`

# Notes

- The labels of the channels are not changed; the reference is stored in the header (`obj.header.recording[:reference]`).
- The recording reference must be common to all EEG channels (e.g. a physical, common electrode, linked ears/mastoids or average reference); REST is not valid for bipolar or Laplacian montages.
- Electrode positions are projected onto the unit sphere centered at the origin of the channel locations coordinate system; their units do not matter.
- Like the average reference, REST uses all EEG channels: remove or interpolate bad channels first.
- With good electrode coverage of the head the result is close to the average reference; the difference is larger for sparse (e.g. 10-20) montages.

# See also

`reference_avg()`, `reference_ce()`

# References

1. Yao D. A method to standardize a reference of scalp EEG recordings to a point at infinity. Physiological Measurement. 2001;22(4):693–711.
2. Yao D, Qin Y, Hu S, Dong L, Bringas Vega ML, Valdés Sosa PA. Which reference should we use for EEG and ERP practice? Brain Topography. 2019;32(4):530–549.
"""
function reference_rest!(
    obj::NA.NEURO;
    ndip::Int64 = 3000,
    rdip::Real = 0.85,
    model::Symbol = :shell3,
)::Nothing
    # validate
    _check_chtype(obj, "eeg")
    _check_var(model, [:shell3, :sphere], "model")
    ndip >= 1 || throw(ArgumentError("ndip must be ≥ 1."))
    rmax = model === :shell3 ? 0.87 : 1.0
    0 < rdip < rmax || throw(ArgumentError("rdip must be in (0, $rmax)."))

    ch = _eeg_ch_idx(obj)
    ch_n = length(ch)
    ch_n >= 3 || throw(ArgumentError("At least 3 EEG channels are needed."))

    # unit vectors toward the electrodes
    locs = _locs_ch_order(obj, ch)
    U = hcat(
        Float64.(locs[!, :loc_x]),
        Float64.(locs[!, :loc_y]),
        Float64.(locs[!, :loc_z]),
    )
    r = sqrt.(sum(abs2, U; dims = 2))
    any(iszero, r) && throw(
        ArgumentError(
            "Some channels have no Cartesian coordinates, use locs_sph2cart() first.",
        ),
    )
    U ./= r

    T = _rest_matrix(U; ndip = ndip, rdip = rdip, model = model)

    for ep_idx = 1:nepochs(obj)
        obj.data[ch, :, ep_idx] = T * @view(obj.data[ch, :, ep_idx])
    end

    obj.header.recording[:reference] = "REST ($(model === :shell3 ? "3-shell" : "homogeneous") sphere, $ndip dipoles)"
    _history!(obj, "reference_rest", (; ndip, rdip, model))

    return nothing
end

# default montage: standard longitudinal bipolar ("double banana")
const _BIP_LONGITUDINAL = [
    "Fz-Cz", "Cz-Pz", "Fp1-F7", "Fp1-F3", "F7-T3", "T3-T5", "T5-O1",
    "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "Fp2-F4", "F8-T4", "T4-T6", "T6-O2",
    "F4-C4", "C4-P4", "P4-O2",
]

# resolve one montage entry into (channel, nothing) or (ch1, ch2);
# labels containing '-' are handled by testing every split point
function _parse_montage_entry(
    ref::String,
    lbls::Vector{String},
)::Tuple{String, Union{Nothing, String}}
    ref in lbls && return (ref, nothing)
    hits = Tuple{String, String}[]
    for i in findall(==('-'), ref)
        a = ref[1:prevind(ref, i)]
        b = ref[nextind(ref, i):end]
        a in lbls && b in lbls && push!(hits, (a, b))
    end
    isempty(hits) &&
        throw(
            ArgumentError("Montage entry \"$ref\": label(s) not found among EEG channels."),
        )
    length(hits) > 1 && throw(ArgumentError("Montage entry \"$ref\" is ambiguous."))
    return hits[1]
end

# location of one montage channel: `:first` copies the location of the first electrode,
# `:mid` uses the midpoint between the two electrodes; the Cartesian midpoint is projected
# back onto the head surface (mean radius of the pair), the polar midpoint is taken between
# the 2-D topographic positions (so it follows whatever projection the polar coordinates use)
function _montage_loc(
    locs::DataFrame,
    lbl::String,
    a::String,
    b::Union{Nothing, String},
    loc::Symbol,
)::Union{Nothing, DataFrame}
    ra = _find_bylabel(locs, a)
    ra isa Int64 || return nothing
    row = locs[[ra], :]
    row[1, :label] = lbl
    (isnothing(b) || loc === :first) && return row
    rb = _find_bylabel(locs, b)
    rb isa Int64 || return nothing

    # Cartesian and spherical
    p1 = [Float64(locs[ra, c]) for c in (:loc_x, :loc_y, :loc_z)]
    p2 = [Float64(locs[rb, c]) for c in (:loc_x, :loc_y, :loc_z)]
    p = (p1 .+ p2) ./ 2
    np = norm(p)
    np > 0 && (p .*= ((norm(p1) + norm(p2)) / 2) / np)
    row[1, :loc_x], row[1, :loc_y], row[1, :loc_z] = p
    row[1, :loc_radius_sph], row[1, :loc_theta_sph], row[1, :loc_phi_sph] = cart2sph(p...)

    # polar
    x1, y1 = pol2cart(locs[ra, :loc_radius], locs[ra, :loc_theta])
    x2, y2 = pol2cart(locs[rb, :loc_radius], locs[rb, :loc_theta])
    row[1, :loc_radius], row[1, :loc_theta] = cart2pol((x1 + x2) / 2, (y1 + y2) / 2)

    return row
end

"""
    reference_custom(obj; <keyword arguments>)

Re-reference EEG channels using a custom bipolar or referential montage.

Each entry in `ref_list` is either a single channel name (copied as-is) or a `"Ch1-Ch2"` pair (output = Ch1 − Ch2). All EEG channels are replaced by the new montage channels; non-EEG channels are preserved.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`
- `ref_list::Vector{String}=["Fz-Cz", "Cz-Pz", "Fp1-F7", "Fp1-F3", "F7-T3", "T3-T5", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "Fp2-F4", "F8-T4", "T4-T6", "T6-O2", "F4-C4", "C4-P4", "P4-O2"]`: montage definition; default is a standard longitudinal bipolar montage
- `ref_name::String=""`: montage name stored in the header; if empty: `"longitudinal-BIP"` for the default montage, otherwise `"bipolar"` or, if the montage also contains single channels, `"custom"`
- `loc::Symbol=:mid`: location of bipolar montage channels:
    - `:mid`: midpoint between the two electrodes
    - `:first`: location of the first electrode of the pair

# Returns

- `NeuroAnalyzer.NEURO`: new object with montage-referenced channels

# Notes

- `"Ch1-Ch2"` → output = amplitude(Ch1) − amplitude(Ch2).
- A montage channel is marked bad if any of its source channels was marked bad.
- Single-channel entries keep the location of their channel; for `"Ch1-Ch2"` entries the location is set according to `loc`. Locations of the replaced EEG channels are removed.
- With `loc=:mid` the Cartesian midpoint is projected back onto the head surface and the spherical coordinates are recalculated from it; the polar midpoint is taken between the 2-D topographic positions.
- A montage channel whose source channel(s) have no location gets no location.
- Markers of a replaced EEG channel are moved to the montage channels that use it; markers of EEG channels not used by the montage are removed.

Examples of montages:

- bipolar transverse: ["Fp2-Fp1", "F8-Fp2", "F8-F4", "F4-Fz", "Fz-F3", "F3-F7", "Fp1-F7", "T4-C4", "C4-Cz", "Cz-C3", "C3-T3", "T6-P4", "P4-Pz", "Pz-P3", "P3-T5", "O2-O1"], "transverse-BIP"
- bipolar longitudinal: ["Fz-Cz", "Cz-Pz", "Pz-Oz", "Fp1-F7", "Fp1-F3", "F7-T7", "F7-T3", "T7-P7", "T7-T5", "T3-P7", "T3-T5", "P7-O1", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "F8-T8", "F8-T4", "T8-P8", "T8-T6", "T4-P8", "T4-T6", "T6-O2", "P8-O2", "Fp2-F4", "F4-C4", "C4-P4", "P4-O2"], "longitudinal-BIP"
- bipolar longitudinal: ["Fz", "Cz", "Pz", "Fp1-F7", "Fp1-F3", "F7-T3", "T3-T5", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "Fp2-F4", "F8-T4", "T4-T6", "T6-O2", "F4-C4", "C4-P4", "P4-O2"], "longitudinal-BIP"
- bipolar longitudinal: ["FPz-Fz", "Fz-Cz", "Cz-Pz", "Pz-Oz", "Fp1-F7", "Fp1-F3", "F7-T7", "F7-T3", "T7-P7", "T7-T5", "T3-P7", "T3-T5", "P7-O1", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "F8-T8", "F8-T4", "T8-P8", "T8-T6", "T4-P8", "T4-T6", "T6-O2", "P8-O2", "Fp2-F4", "F4-C4", "C4-P4", "P4-O2"], "longitudinal-BIP"

# See also

`reference_ce()`, `reference_avg()`

# Examples

```julia
eeg = reference_custom(eeg; ref_list = ["Fz-Cz", "Cz-Pz"], ref_name = "midline")
```
"""
function reference_custom(
    obj::NA.NEURO;
    ref_list::Vector{String} = _BIP_LONGITUDINAL,
    ref_name::String = "",
    loc::Symbol = :mid,
)::NA.NEURO
    obj_new = deepcopy(obj)
    reference_custom!(obj_new; ref_list = ref_list, ref_name = ref_name, loc = loc)

    return obj_new
end

"""
    reference_custom!(obj; <keyword arguments>)

Re-reference EEG channels using a custom bipolar or referential montage in-place.

Each entry in `ref_list` is either a single channel name (copied as-is) or a `"Ch1-Ch2"` pair (output = Ch1 − Ch2). All EEG channels are replaced by the new montage channels; non-EEG channels are preserved.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; must be of type `"eeg"`; modified in-place
- `ref_list::Vector{String}=["Fz-Cz", "Cz-Pz", "Fp1-F7", "Fp1-F3", "F7-T3", "T3-T5", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "Fp2-F4", "F8-T4", "T4-T6", "T6-O2", "F4-C4", "C4-P4", "P4-O2"]`: montage definition; default is a standard longitudinal bipolar montage
- `ref_name::String=""`: montage name stored in the header; if empty: `"longitudinal-BIP"` for the default montage, otherwise `"bipolar"` or, if the montage also contains single channels, `"custom"`
- `loc::Symbol=:mid`: location of bipolar montage channels:
    - `:mid`: midpoint between the two electrodes
    - `:first`: location of the first electrode of the pair

# Returns

- `Nothing`

# Notes

- `"Ch1-Ch2"` → output = amplitude(Ch1) − amplitude(Ch2).
- A montage channel is marked bad if any of its source channels was marked bad.
- Single-channel entries keep the location of their channel; for `"Ch1-Ch2"` entries the location is set according to `loc`. Locations of the replaced EEG channels are removed.
- With `loc=:mid` the Cartesian midpoint is projected back onto the head surface and the spherical coordinates are recalculated from it; the polar midpoint is taken between the 2-D topographic positions.
- A montage channel whose source channel(s) have no location gets no location.
- Markers of a replaced EEG channel are moved to the montage channels that use it; markers of EEG channels not used by the montage are removed.

Examples of montages:

- bipolar transverse: ["Fp2-Fp1", "F8-Fp2", "F8-F4", "F4-Fz", "Fz-F3", "F3-F7", "Fp1-F7", "T4-C4", "C4-Cz", "Cz-C3", "C3-T3", "T6-P4", "P4-Pz", "Pz-P3", "P3-T5", "O2-O1"], "transverse-BIP"
- bipolar longitudinal: ["Fz-Cz", "Cz-Pz", "Pz-Oz", "Fp1-F7", "Fp1-F3", "F7-T7", "F7-T3", "T7-P7", "T7-T5", "T3-P7", "T3-T5", "P7-O1", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "F8-T8", "F8-T4", "T8-P8", "T8-T6", "T4-P8", "T4-T6", "T6-O2", "P8-O2", "Fp2-F4", "F4-C4", "C4-P4", "P4-O2"], "longitudinal-BIP"
- bipolar longitudinal: ["Fz", "Cz", "Pz", "Fp1-F7", "Fp1-F3", "F7-T3", "T3-T5", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "Fp2-F4", "F8-T4", "T4-T6", "T6-O2", "F4-C4", "C4-P4", "P4-O2"], "longitudinal-BIP"
- bipolar longitudinal: ["FPz-Fz", "Fz-Cz", "Cz-Pz", "Pz-Oz", "Fp1-F7", "Fp1-F3", "F7-T7", "F7-T3", "T7-P7", "T7-T5", "T3-P7", "T3-T5", "P7-O1", "T5-O1", "F3-C3", "C3-P3", "P3-O1", "Fp2-F8", "F8-T8", "F8-T4", "T8-P8", "T8-T6", "T4-P8", "T4-T6", "T6-O2", "P8-O2", "Fp2-F4", "F4-C4", "C4-P4", "P4-O2"], "longitudinal-BIP"

# See also

`reference_ce()`, `reference_avg()`

# Examples

```julia
reference_custom!(eeg; ref_list = ["Fz-Cz", "Cz-Pz"], ref_name = "midline")
```
"""
function reference_custom!(
    obj::NA.NEURO;
    ref_list::Vector{String} = _BIP_LONGITUDINAL,
    ref_name::String = "",
    loc::Symbol = :mid,
)::Nothing
    _check_chtype(obj, "eeg")
    isempty(ref_list) && throw(ArgumentError("ref_list must not be empty."))
    _check_var(loc, [:mid, :first], "loc")

    ch = _eeg_ch_idx(obj)
    ch_lbls = labels(obj)[ch]
    lbl2idx = Dict(l => ch[i] for (i, l) in enumerate(ch_lbls))
    entries = [_parse_montage_entry(ref, ch_lbls) for ref in ref_list]

    n_new = length(ref_list)
    ep_n = nepochs(obj)
    rec0 = obj.header.recording
    _rec_filters!(rec0)
    # filters of a montage channel: the lower low-pass and the higher high-pass frequency of
    # its electrodes
    lp_new = [
        isnothing(b) ? rec0[:lowpass][lbl2idx[a]] :
        min(rec0[:lowpass][lbl2idx[a]], rec0[:lowpass][lbl2idx[b]]) for
        (a, b) in entries
    ]
    hp_new = [
        isnothing(b) ? rec0[:highpass][lbl2idx[a]] :
        max(rec0[:highpass][lbl2idx[a]], rec0[:highpass][lbl2idx[b]]) for
        (a, b) in entries
    ]
    notch_new = [
        isnothing(b) ? copy(rec0[:notch][lbl2idx[a]]) :
        sort(unique(vcat(rec0[:notch][lbl2idx[a]], rec0[:notch][lbl2idx[b]]))) for
        (a, b) in entries
    ]
    # impedance of a montage channel: the higher impedance of its electrodes (NaN: unknown for
    # any of them)
    imp = _ch_impedance(obj)
    imp_new = [
        isnothing(b) ? imp[lbl2idx[a]] : max(imp[lbl2idx[a]], imp[lbl2idx[b]]) for
        (a, b) in entries
    ]
    s = zeros(n_new, epoch_len(obj), ep_n)
    bad_new = zeros(Bool, n_new)
    for (k, (a, b)) in enumerate(entries)
        ia = lbl2idx[a]
        if isnothing(b)
            @views s[k, :, :] .= obj.data[ia, :, :]
            bad_new[k] = rec0[:bad_channel][ia]
        else
            ib = lbl2idx[b]
            @views s[k, :, :] .= obj.data[ia, :, :] .- obj.data[ib, :, :]
            bad_new[k] = rec0[:bad_channel][ia] || rec0[:bad_channel][ib]
        end
    end

    # rebuild the object: montage channels first, then the non-EEG channels
    # (done directly instead of delete_channel(), which refuses to delete all channels)
    keep = setdiff(1:nchannels(obj), ch)
    rec = obj.header.recording
    obj.data = vcat(s, obj.data[keep, :, :])
    rec[:label] = vcat(ref_list, rec0[:label][keep])
    # markers of the replaced channels: moved to the montage channels using them
    mmap = Dict(l => String[] for l in ch_lbls)
    for (k, (a, b)) in enumerate(entries)
        push!(mmap[a], ref_list[k])
        isnothing(b) || push!(mmap[b], ref_list[k])
    end
    n_del = _markers_map_channels!(obj.markers, mmap)
    n_del > 0 && _info("$n_del marker(s) of channels not used by the montage removed")
    rec[:channel_type] = vcat(fill("eeg", n_new), rec0[:channel_type][keep])
    for f in (:unit, :transducers, :gain)
        rec[f] = vcat(fill(rec0[f][ch[1]], n_new), rec0[f][keep])
    end
    rec[:impedance] = vcat(imp_new, imp[keep])
    rec[:lowpass] = vcat(lp_new, rec0[:lowpass][keep])
    rec[:highpass] = vcat(hp_new, rec0[:highpass][keep])
    rec[:notch] = vcat(notch_new, rec0[:notch][keep])
    rec[:bad_channel] = vcat(bad_new, collect(Bool, rec0[:bad_channel][keep]))
    rec[:channel_order] = _sort_channels(rec[:channel_type])
    rec[:reference] =
        !isempty(ref_name) ? ref_name :
        ref_list == _BIP_LONGITUDINAL ? "longitudinal-BIP" :
        any(e -> isnothing(e[2]), entries) ? "custom" : "bipolar"

    # montage channel locations replace the EEG channel locations
    eeg_loc_rows = _find_bylabel(obj.locs, ch_lbls)
    new_locs = filter(
        !isnothing,
        [
            _montage_loc(obj.locs, ref_list[k], a, b, loc) for
            (k, (a, b)) in enumerate(entries)
        ],
    )
    obj.locs = vcat(
        new_locs...,
        obj.locs[setdiff(1:size(obj.locs, 1), eeg_loc_rows), :];
        cols = :setequal,
    )

    _history!(obj, "reference_custom", (; ref_list, ref_name, loc))

    return nothing
end
