export repair_boundaries
export repair_boundaries!

"""
    _rb_ramp(n; rising)

Raised-cosine ramp of `n` samples from ~0 to 1 (`rising = true`) or from 1 to ~0.
"""
function _rb_ramp(n::Int64; rising::Bool)::Vector{Float64}
    u = (1:n) ./ n
    r = sin.(π / 2 .* u) .^ 2
    return rising ? r : reverse(r)
end

"""
    _rb_offset!(x, b, wl, wr)

Remove the level step between `x[b - 1]` and `x[b]`: the step is the difference of the mean levels of the `wl` samples before and the `wr` samples after the joint; half of it is added before and half subtracted after the joint, with raised-cosine ramps over the same windows (the correction is local: the signal outside the windows is not changed).

# Returns

- `Float64`: the removed step
"""
function _rb_offset!(x::AbstractVector, b::Int64, wl::Int64, wr::Int64)::Float64
    d = mean(@view(x[b:(b + wr - 1)])) - mean(@view(x[(b - wl):(b - 1)]))
    @views x[(b - wl):(b - 1)] .+= (d / 2) .* _rb_ramp(wl; rising = true)
    @views x[b:(b + wr - 1)] .-= (d / 2) .* _rb_ramp(wr; rising = false)
    return d
end

"""
    _rb_linfit(y)

Least-squares line fitted to `y` (positions `1:length(y)`), evaluated at the same positions.
"""
function _rb_linfit(y::AbstractVector)::Vector{Float64}
    n = length(y)
    t = collect(1.0:n)
    tm = mean(t)
    ym = mean(y)
    c = sum((t .- tm) .* (y .- ym)) / sum(abs2, t .- tm)
    return ym .+ c .* (t .- tm)
end

"""
    _rb_crossfade(l, r)

Crossfade of two vectors of equal length `n` (the end of the segment before the joint and the start of the segment after it) into one vector of length `n`: their linear trends are blended with equal-gain weights (`cos²`, `sin²`; continuous level) and the residuals around the trends with equal-power weights (`cos`, `sin`; no loss of amplitude of uncorrelated signals in the middle of the crossfade).
"""
function _rb_crossfade(l::AbstractVector, r::AbstractVector)::Vector{Float64}
    n = length(l)
    u = ((1:n) .- 0.5) ./ n
    wo = cos.(π / 2 .* u)
    wi = sin.(π / 2 .* u)
    tl = _rb_linfit(l)
    tr = _rb_linfit(r)
    return @. tl * wo^2 + tr * wi^2 + (l - tl) * wo + (r - tr) * wi
end

"""
    _rb_tag!(markers, idx, method)

Append `" (repaired: <method>)"` to the values of the boundary markers `idx`.
"""
function _rb_tag!(markers::DataFrame, idx::AbstractVector{Bool}, method::Symbol)::Nothing
    for i in findall(idx)
        v = markers[i, :value]
        markers[i, :value] = isempty(v) ? "repaired: $method" : "$v (repaired: $method)"
    end
    return nothing
end

"""
    repair_boundaries(obj; <keyword arguments>)

Repair the signal at discontinuities: markers of type `"boundary"` (cuts of `trim()`, joints of `join_epochs()` and `merge_epochs()`).

Methods:

- `:offset`: remove the level step at each boundary. The step is the difference of the mean levels in windows of `wlen` seconds before and after the boundary; half of it is added before and half subtracted after the boundary with raised-cosine ramps over the same windows, so the correction is local and the signal outside the windows keeps its level. The signal length is not changed; works for continuous and epoched objects.
- `:crossfade`: overlap the last `wlen` seconds before each boundary with the first `wlen` seconds after it and blend them: linear trends with equal-gain raised-cosine weights (continuous level) and the fluctuations around them with equal-power weights (no dip of the amplitude). Each boundary shortens the signal by `wlen` seconds; markers after it are shifted back and the boundary marker is placed in the middle of the crossfade. Continuous objects only.

Only signal channels (e.g. EEG, MEG, NIRS) are repaired; other channels (e.g. markers) are cut at the middle of the crossfade (`:crossfade`) or left unchanged (`:offset`). Windows are shortened at short segments (to half of a segment between two boundaries); boundaries with segments shorter than 4 samples are skipped.

The boundary markers are kept: the signal on both sides of a boundary is still not continuous in time, and `filter()` and the analyses using boundaries still treat the segments separately. Repaired samples are interpolated, not recorded data: the value of each repaired boundary marker gets the suffix `" (repaired: <method>)"` (e.g. `"join (repaired: crossfade)"`); skipped boundaries are not marked.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `method::Symbol=:crossfade`: repair method: `:offset` or `:crossfade`
- `wlen::Real=0.1`: window length in seconds (`:offset`: windows of the level estimation and of the correction ramps on each side; `:crossfade`: length of the crossfade)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`trim()`, `join_epochs()`, `merge_epochs()`

# Examples

```julia
eeg = trim(eeg; seg = (20, 30))
eeg = repair_boundaries(eeg; method = :crossfade, wlen = 0.2)
```
"""
function repair_boundaries(
    obj::NA.NEURO;
    method::Symbol = :crossfade,
    wlen::Real = 0.1,
)::NA.NEURO
    obj_new = deepcopy(obj)
    repair_boundaries!(obj_new; method = method, wlen = wlen)
    return obj_new
end

"""
    repair_boundaries!(obj; <keyword arguments>)

Repair the signal at discontinuities in-place: markers of type `"boundary"` (cuts of `trim()`, joints of `join_epochs()` and `merge_epochs()`).

Methods:

- `:offset`: remove the level step at each boundary. The step is the difference of the mean levels in windows of `wlen` seconds before and after the boundary; half of it is added before and half subtracted after the boundary with raised-cosine ramps over the same windows, so the correction is local and the signal outside the windows keeps its level. The signal length is not changed; works for continuous and epoched objects.
- `:crossfade`: overlap the last `wlen` seconds before each boundary with the first `wlen` seconds after it and blend them: linear trends with equal-gain raised-cosine weights (continuous level) and the fluctuations around them with equal-power weights (no dip of the amplitude). Each boundary shortens the signal by `wlen` seconds; markers after it are shifted back and the boundary marker is placed in the middle of the crossfade. Continuous objects only.

Only signal channels (e.g. EEG, MEG, NIRS) are repaired; other channels (e.g. markers) are cut at the middle of the crossfade (`:crossfade`) or left unchanged (`:offset`). Windows are shortened at short segments (to half of a segment between two boundaries); boundaries with segments shorter than 4 samples are skipped.

The boundary markers are kept: the signal on both sides of a boundary is still not continuous in time, and `filter()` and the analyses using boundaries still treat the segments separately. Repaired samples are interpolated, not recorded data: the value of each repaired boundary marker gets the suffix `" (repaired: <method>)"` (e.g. `"join (repaired: crossfade)"`); skipped boundaries are not marked.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `method::Symbol=:crossfade`: repair method: `:offset` or `:crossfade`
- `wlen::Real=0.1`: window length in seconds (`:offset`: windows of the level estimation and of the correction ramps on each side; `:crossfade`: length of the crossfade)

# Returns

- `Nothing`

# See also

`trim()`, `join_epochs()`, `merge_epochs()`

# Examples

```julia
trim!(eeg; seg = (20, 30))
repair_boundaries!(eeg; method = :crossfade, wlen = 0.2)
```
"""
function repair_boundaries!(
    obj::NA.NEURO;
    method::Symbol = :crossfade,
    wlen::Real = 0.1,
)::Nothing
    # validate
    _check_var(method, [:offset, :crossfade], "method")
    wlen > 0 || throw(ArgumentError("wlen must be > 0."))
    method === :crossfade &&
        nepochs(obj) > 1 &&
        throw(ArgumentError("method = :crossfade must be applied to continuous object."))

    fs = sr(obj)
    nw = round(Int64, wlen * fs)
    nw >= 2 || throw(ArgumentError("wlen must be ≥ $(2 / fs) s (2 samples)."))

    # signal channels are repaired, other channels (e.g. markers) are only cut
    sig = findall(in(_SIGNAL_CH_TYPES), obj.header.recording[:channel_type])
    isempty(sig) && throw(ArgumentError("OBJ has no signal channels."))

    # segments between boundaries, per epoch
    segs = _boundary_segments(obj)
    if all(s -> length(s) == 1, segs)
        _info("No boundary markers: nothing to repair.")
        return nothing
    end

    _has_ssp(obj) && _warn(
        "OBJ contains SSP projections data, you should apply them before modifying OBJ data.",
    )

    n_rep = 0
    n_skip = 0

    if method === :offset
        for ep in eachindex(segs), k = 1:(length(segs[ep]) - 1)
            r1 = segs[ep][k]
            r2 = segs[ep][k + 1]
            # windows: at most half of a segment between two boundaries
            wl = min(nw, k == 1 ? length(r1) : length(r1) ÷ 2)
            wr = min(nw, k + 1 == length(segs[ep]) ? length(r2) : length(r2) ÷ 2)
            if wl < 2 || wr < 2
                n_skip += 1
                continue
            end
            b = first(r2)
            for ch in sig
                _rb_offset!(@view(obj.data[ch, :, ep]), b, wl, wr)
            end
            s_b = (ep - 1) * epoch_len(obj) + b
            _rb_tag!(
                obj.markers,
                [
                    m[:type] == "boundary" && t2s(m[:start], fs) == s_b for
                    m in eachrow(obj.markers)
                ],
                method,
            )
            n_rep += 1
        end
    else
        rs = segs[1]
        # last boundary first: the positions of the earlier ones do not change
        for k = (length(rs) - 1):-1:1
            r1 = rs[k]
            r2 = rs[k + 1]
            n = min(
                nw,
                k == 1 ? length(r1) - 1 : length(r1) ÷ 2,
                k + 1 == length(rs) ? length(r2) - 1 : length(r2) ÷ 2,
            )
            if n < 2
                n_skip += 1
                continue
            end
            b = first(r2)
            il = (b - n):(b - 1)
            ir = b:(b + n - 1)
            blend = Matrix{Float64}(undef, size(obj.data, 1), n)
            h = n ÷ 2
            for ch in axes(obj.data, 1)
                if ch in sig
                    blend[ch, :] = _rb_crossfade(obj.data[ch, il, 1], obj.data[ch, ir, 1])
                else
                    # non-signal channels: cut in the middle of the crossfade
                    blend[ch, :] =
                        vcat(obj.data[ch, il[1:h], 1], obj.data[ch, ir[(h + 1):n], 1])
                end
            end
            obj.data = cat(
                obj.data[:, 1:(b - n - 1), :],
                reshape(blend, size(blend)..., 1),
                obj.data[:, (b + n):end, :];
                dims = 2,
            )
            # markers: the samples from b on move back by n (those inside the crossfade
            # into it); the boundary marker goes to the middle of the crossfade
            is_b = [
                m[:type] == "boundary" && t2s(m[:start], fs) == b for
                m in eachrow(obj.markers)
            ]
            obj.markers = _remap_markers(obj.markers, fs, s -> s >= b ? s - n : s)
            obj.markers[is_b, :start] .= s2t(b - n + h, fs)
            _rb_tag!(obj.markers, is_b, method)
            n_rep += 1
        end
        obj.markers = sort(obj.markers, :start)
        obj.time_pts, obj.epoch_time = _get_t(obj)
    end

    n_skip > 0 && _warn("$n_skip boundaries skipped (segments too short).")
    _info("Boundaries repaired: $n_rep ($method)")

    _history!(obj, "repair_boundaries", (; method, wlen))

    return nothing
end
