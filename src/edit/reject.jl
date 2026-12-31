export channel_reject
export channel_reject!
export epoch_reject
export epoch_reject!
export segment_reject
export segment_reject!

const _REJECT_METHODS = [
    :flat, :rmse, :rmsd, :euclid, :var, :p2p, :tkeo, :kurt, :z, :ransac, :amp, :imp,
    :mwp2p, :step, :diff, :blink,
]

# methods finding a single event in the epoch, with absolute thresholds: only for epochs and segments
const _REJECT_EVENTS = (:mwp2p, :step, :diff, :blink)

# methods comparing a per-channel statistic between channels (channel_reject) or epochs
# (epoch_reject) with robust z-scores; :var is two-sided (high and low variance)
const _REJECT_ROBUST = (:rmse, :rmsd, :euclid, :var, :p2p, :tkeo, :kurt, :z)

# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

"""
    _robust_z(x)

Robust z-scores of `x`: (x - median) / (1.4826 × MAD). If the MAD is 0 (more than half of the values are identical), the mean absolute deviation is used instead; constant input gives zeros.
"""
function _robust_z(x::AbstractVector{<:Real})::Vector{Float64}
    m = median(x)
    s = 1.4826 * median(abs.(x .- m))
    s == 0 && (s = 1.2533 * mean(abs.(x .- m)))
    s == 0 && return zeros(length(x))
    return (x .- m) ./ s
end

"""
    _reject_windows(n, w)

Non-overlapping windows of `w` samples covering a signal of `n` samples (at least one window; a signal shorter than `w` is one window).
"""
function _reject_windows(n::Int64, w::Int64)::Vector{UnitRange{Int64}}
    w >= n && return [1:n]
    return [i:(i + w - 1) for i = 1:w:(n - w + 1)]
end

"""
    _reject_stat(s, method; <keyword arguments>)

Statistic of each channel (row) of `s` (channels × samples, one epoch) for the robust detection methods; larger values are more abnormal (for `:var` both tails are abnormal).
"""
function _reject_stat(
    s::AbstractMatrix,
    method::Symbol;
    w::Int64,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    threaded::Bool = false,
)::Vector{Float64}
    ch_n, n = size(s)
    # per-channel statistics, in parallel for continuous data (see _reject_flags())
    chmap(f) = Vector{Float64}(_tmap(f, ch_n; threaded = threaded))
    # small offset: the logarithm of 0 (flat signal) stays finite
    lg(x) = log(x + 1e-12)
    if method in (:rmse, :rmsd, :euclid)
        # distance from the median signal of all channels
        m = vec(median(s; dims = 1))
        d = s .- m'
        method === :rmse && return chmap(i -> lg(sqrt(mean(abs2, @view(d[i, :])))))
        # :rmsd ignores a constant offset between the channel and the median signal
        method === :rmsd && return chmap(i -> lg(std(@view(d[i, :]))))
        return chmap(i -> lg(sqrt(sum(abs2, @view(d[i, :])))))
    elseif method === :var
        return chmap(i -> lg(var(@view(s[i, :]))))
    elseif method === :p2p
        win = _reject_windows(n, w)
        return chmap(
            i ->
                lg(maximum(maximum(@view(s[i, r])) - minimum(@view(s[i, r])) for r in win)),
        )
    elseif method === :kurt
        # excess kurtosis; a flat signal (undefined kurtosis) gets the median of the other
        # channels, so that it is not flagged
        k = chmap(i -> kurtosis(@view(s[i, :])))
        k[isnan.(k)] .= all(isnan, k) ? 0.0 : median(filter(!isnan, k))
        return k
    elseif method === :tkeo
        return chmap(i -> lg(mean(abs.(_tkeo(s[i, :]; method = tkeo_method)))))
    elseif method === :z
        # fraction of outlying samples: robust z-score within the channel > z
        return chmap(i -> count(abs.(_robust_z(@view(s[i, :]))) .> z) / n)
    end
    return throw(ArgumentError("Unknown method :$method."))
end

"""
    _reject_absolute(s, method; <keyword arguments>)

Bad-channel flags of each channel (row) of `s` (channels × samples, one epoch) for the methods with absolute criteria (`:flat`, `:amp`, `:z`).
"""
function _reject_absolute(
    s::AbstractMatrix,
    method::Symbol;
    w::Int64,
    flat_tol::Real,
    flat_fr::Real,
    amp_t::Real,
    z::Real,
    p::Real,
    threaded::Bool = false,
)::Vector{Bool}
    ch_n, n = size(s)
    chmap(f) = Vector{Bool}(_tmap(f, ch_n; threaded = threaded))
    if method === :flat
        # fraction of windows in which the signal is (nearly) constant
        win = _reject_windows(n, w)
        return chmap(
            i -> count(std(@view(s[i, r])) < flat_tol for r in win) / length(win) > flat_fr,
        )
    elseif method === :amp
        return chmap(i -> maximum(abs, @view(s[i, :])) > amp_t)
    end
    return throw(ArgumentError("Unknown method :$method."))
end

# settings of the methods `_REJECT_EVENTS`: windows in samples (rounded down: never longer than
# given), thresholds; `n`: number of samples of an epoch, `t_idx`: its tested samples
function _reject_events_check(
    method::Vector{Symbol}, n::Int64, t_idx::AbstractVector{Int64}, fs::Int64;
    mw::Real, mw_step::Real, p2p_t::Real, step_t::Real, diff_t::Real,
    blink_w::Real, blink_r::Real, blink_t::Real,
)::NamedTuple
    for (x, nm) in ((p2p_t, "p2p_t"), (step_t, "step_t"), (diff_t, "diff_t"))
        x > 0 || throw(ArgumentError("$nm must be > 0."))
    end
    blink_t >= 0 || throw(ArgumentError("blink_t must be ≥ 0."))
    mw_step > 0 || throw(ArgumentError("mw_step must be > 0."))
    _in(blink_r, (0, 1), "blink_r")
    smp(t) = floor(Int64, t * fs + 1e-6)
    w, bw = smp(mw), smp(blink_w)
    if :mwp2p in method || :step in method
        2 <= w <= length(t_idx) || throw(
            ArgumentError(
                "mw must be in [$(2 / fs), $(length(t_idx) / fs)] s (2 samples to the length of the tested signal).",
            ),
        )
    end
    if :blink in method
        4 <= bw <= n || throw(
            ArgumentError(
                "blink_w must be in [$(4 / fs), $(n / fs)] s (4 samples to the length of the signal).",
            ),
        )
    end
    return (;
        w, dw = max(1, smp(mw_step)), p2p_t, step_t, diff_t, bw, blink_r, blink_t, t_idx,
    )
end

# is there an event in the signal `x`? `ev`: settings, see `_reject_events_check()`
function _reject_event(x::AbstractVector{<:Real}, method::Symbol, ev::NamedTuple)::Bool
    n = length(x)
    method === :diff && return any(i -> abs(x[i + 1] - x[i]) > ev.diff_t, 1:(n - 1))
    method === :blink && return _has_blink(x, ev.bw, ev.blink_r, ev.blink_t, ev.t_idx)
    win = 1:(ev.dw):(n - ev.w + 1)
    if method === :mwp2p
        return any(win) do i
            lo, hi = extrema(@view(x[i:(i + ev.w - 1)]))
            return hi - lo > ev.p2p_t
        end
    end
    # :step: means of the two halves of the window
    h = cld(ev.w, 2)
    return any(win) do i
        m1 = mean(@view(x[i:(i + h - 1)]))
        m2 = mean(@view(x[(i + h):(i + ev.w - 1)]))
        return abs(m2 - m1) > ev.step_t
    end
end

"""
    _has_blink(x, w, r, a, peak)

Does the signal contain a deflection with the shape of a blink? A template (Gaussian curve, about as wide as a blink of `w` samples) is centered at each of the samples `peak` and compared with the signal within ± `w` samples; at the edges only with the part inside the signal, so that blinks cut by the edges are also found.

# Arguments

- `x::AbstractVector{<:Real}`
- `w::Int64`: duration of a blink (samples)
- `r::Real`: minimum correlation with the template (absolute value: upward and downward deflections)
- `a::Real`: minimum amplitude of the fitted template (absolute value)
- `peak::AbstractVector{Int64}`: samples where the peak of the blink may be

# Returns

- `Bool`
"""
function _has_blink(
    x::AbstractVector{<:Real}, w::Int64, r::Real, a::Real, peak::AbstractVector{Int64},
)::Bool
    n = length(x)
    # (SD of the Gaussian curve closest to a Chebyshev window of this length, 100 dB)
    t = Float64[exp(-(k / (0.1475 * w))^2 / 2) for k = (-w):w]
    for c in peak
        i1, i2 = max(1, c - w), min(n, c + w)
        l = i2 - i1 + 1
        l >= w || continue
        # sums for the regression of the signal on the template
        st, sx, stt, sxx, stx = 0.0, 0.0, 0.0, 0.0, 0.0
        @inbounds for i = i1:i2
            tt, xx = t[i - c + w + 1], Float64(x[i])
            st += tt
            sx += xx
            stt += tt * tt
            sxx += xx * xx
            stx += tt * xx
        end
        ct, cx, ctx = stt - st^2 / l, sxx - sx^2 / l, stx - st * sx / l
        # (constant signal: no blink)
        ct > 0 && cx > 1e-12 * sxx || continue
        abs(ctx) / sqrt(ct * cx) > r && abs(ctx) / ct > a && return true
    end
    return false
end

"""
    _reject_neighbors(s, xyz; <keyword arguments>)

Statistic of the `:ransac` method: the signal of each channel is predicted from its 3 nearest neighbors (inverse-distance weighted mean); the statistic is the median correlation between the channel and the prediction in windows of `w` samples (a flat channel has correlation 0).
"""
function _reject_neighbors(
    s::AbstractMatrix,
    xyz::AbstractMatrix;
    w::Int64,
    threaded::Bool = false,
)::Vector{Float64}
    ch_n, n = size(s)
    k = min(3, ch_n - 1)
    win = _reject_windows(n, w)
    # channels in parallel for continuous data (see _reject_flags())
    rc = _tmap(ch_n; threaded = threaded) do i
        d = [
            i == j ? Inf : sqrt(sum(abs2, @view(xyz[i, :]) .- @view(xyz[j, :]))) for
            j = 1:ch_n
        ]
        nb = sortperm(d)[1:k]
        wt = 1 ./ max.(d[nb], 1e-6)
        pred = vec(sum(s[nb, :] .* wt; dims = 1)) ./ sum(wt)
        r = [cor(@view(s[i, rw]), @view(pred[rw])) for rw in win]
        # a constant window (e.g. flat channel) has no correlation
        r[isnan.(r)] .= 0.0
        return median(r)
    end
    return Vector{Float64}(rc)
end

"""
    _reject_flags(obj; <keyword arguments>)

Flags (channels × epochs) of one detection method; `across` sets how the robust statistics are compared: `:channels` (between the channels of each epoch, for `channel_reject()`) or `:epochs` (between the epochs of each channel, for `epoch_reject()`).
"""
function _reject_flags(
    obj::NA.NEURO,
    ch::Vector{Int64},
    method::Symbol;
    across::Symbol,
    w::Int64,
    flat_tol::Real,
    flat_fr::Real,
    p::Real,
    tkeo_method::Symbol,
    z::Real,
    ransac_r::Real,
    ransac_tr::Real,
    amp_t::Real,
    data::Union{Nothing, AbstractArray{<:Real, 3}} = nothing,
    ev::NamedTuple = (;),
)::Matrix{Bool}
    ch_n = length(ch)
    # signal of the selected channels (channels × samples × epochs); `data` replaces it,
    # e.g. by the segments of a continuous recording (segment_reject())
    x = isnothing(data) ? @view(obj.data[ch, :, :]) : data
    size(x, 1) == ch_n || throw(ArgumentError("data must have $ch_n channels."))
    ep_n = size(x, 3)
    # Matrix{Bool}, not a BitMatrix: elements are written from several threads, and
    # neighbouring bits of a BitMatrix share a machine word (concurrent writes are lost)
    flags = fill(false, ch_n, ep_n)
    # fewer epochs than threads (e.g. continuous data): channels are processed in parallel
    # within each epoch
    inner = ep_n < Threads.nthreads()

    if method in _REJECT_EVENTS
        Threads.@threads for ep_idx = 1:ep_n
            for ch_idx = 1:ch_n
                flags[ch_idx, ep_idx] =
                    _reject_event(@view(x[ch_idx, :, ep_idx]), method, ev)
            end
        end
    elseif method === :z && across === :epochs
        # fraction of samples of each epoch outlying from the whole channel (robust z-score
        # computed from all epochs of the channel) > z; the epoch is flagged if the fraction
        # exceeds 1 - p
        Threads.@threads for ch_idx = 1:ch_n
            xc = @view(x[ch_idx, :, :])
            xz = reshape(_robust_z(vec(xc)), size(xc))
            for ep_idx = 1:ep_n
                flags[ch_idx, ep_idx] =
                    count(>(z), abs.(@view(xz[:, ep_idx]))) / size(xc, 1) > 1 - p
            end
        end
    elseif method in _REJECT_ROBUST
        st = zeros(ch_n, ep_n)
        Threads.@threads for ep_idx = 1:ep_n
            st[:, ep_idx] = _reject_stat(
                @view(x[:, :, ep_idx]), method; w = w,
                tkeo_method = tkeo_method, z = z, threaded = inner,
            )
        end
        rz = similar(st)
        if across === :channels
            for ep_idx = 1:ep_n
                rz[:, ep_idx] = _robust_z(st[:, ep_idx])
            end
        else
            for ch_idx = 1:ch_n
                rz[ch_idx, :] = _robust_z(st[ch_idx, :])
            end
        end
        flags .= method === :var ? abs.(rz) .> z : rz .> z
        # :z: in addition, more than 1 - p of the samples must be outliers
        method === :z && (flags .&= st .> 1 - p)
    elseif method === :ransac
        _check_chtype(obj, ["eeg", "seeg", "ecog", "ieeg", "meg"])
        ch_list = labels(obj)[ch]
        loc_labels = lowercase.(obj.locs[!, :label])
        loc_idx = [findfirst(==(lowercase(l)), loc_labels) for l in ch_list]
        any(isnothing, loc_idx) &&
            throw(ArgumentError(":ransac requires locations of all channels."))
        xyz = Matrix{Float64}(obj.locs[Vector{Int64}(loc_idx), [:loc_x, :loc_y, :loc_z]])
        rc = zeros(ch_n, ep_n)
        Threads.@threads for ep_idx = 1:ep_n
            rc[:, ep_idx] = _reject_neighbors(
                @view(x[:, :, ep_idx]), xyz; w = w, threaded = inner,
            )
        end
        # abnormally low correlation compared with the other channels (or epochs) and below ransac_r
        rz = similar(rc)
        if across === :channels
            for ep_idx = 1:ep_n
                rz[:, ep_idx] = _robust_z(rc[:, ep_idx])
            end
        else
            for ch_idx = 1:ch_n
                rz[ch_idx, :] = _robust_z(rc[ch_idx, :])
            end
        end
        flags .= (rz .< -z) .& (rc .< ransac_r)
    else
        Threads.@threads for ep_idx = 1:ep_n
            flags[:, ep_idx] = _reject_absolute(
                @view(x[:, :, ep_idx]), method;
                w = w, flat_tol = flat_tol, flat_fr = flat_fr, amp_t = amp_t, z = z,
                p = p, threaded = inner,
            )
        end
    end

    return flags
end

# shared validation of channel_reject() and epoch_reject()
function _reject_check(obj, ch, method, p, tc, z, ransac_r, ransac_tr, w, imp_t)
    _in(p, (0, 1), "p")
    _in(tc, (0, 1), "tc")
    _in(ransac_r, (0, 1), "ransac_r")
    _in(ransac_tr, (0, 1), "ransac_tr")
    z > 0 || throw(ArgumentError("z must be > 0."))
    w >= 2 || throw(ArgumentError("w must be ≥ 2."))
    imp_t > 0 || throw(ArgumentError("imp_t must be > 0."))
    method = method isa Symbol ? [method] : method
    for m in method
        _check_var(m, _REJECT_METHODS, "method")
    end
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    return ch, method
end

# channels `ch` with electrode impedance > `imp_t` kΩ (:imp method); channels of unknown
# impedance are not flagged
function _reject_impedance(
    obj::NA.NEURO, ch::Vector{Int64}, imp_t::Real,
)::Vector{Bool}
    imp = _ch_impedance(obj)[ch]
    n = count(isnan, imp)
    n == length(ch) && throw(
        ArgumentError(
            ":imp requires electrode impedances; they are unknown for all selected channels (obj.header.recording[:impedance]).",
        ),
    )
    n > 0 && _info("Impedance of $n channel$(_pl(n)) is unknown (not tested)")
    return imp .> imp_t
end

# channels and methods used by epoch_reject() and segment_reject(): the impedance is one value
# per channel, so :imp does not detect epochs, but leaves the channels with high impedance out
function _reject_drop_impedance(
    obj::NA.NEURO, ch::Vector{Int64}, method::Vector{Symbol}, imp_t::Real,
)::Tuple{Vector{Int64}, Vector{Symbol}}
    :imp in method || return ch, method
    method = Base.filter(!=(:imp), method)
    isempty(method) && throw(
        ArgumentError(
            ":imp must be combined with other methods: impedance does not differ between epochs; use channel_reject() to detect channels with high impedance.",
        ),
    )
    bad = _reject_impedance(obj, ch, imp_t)
    all(bad) && throw(
        ArgumentError("Impedances of all selected channels are > $imp_t kΩ."),
    )
    any(bad) && _info(
        "Channel$(_pl(count(bad))) with impedance > $imp_t kΩ left out: $(join(labels(obj)[ch[bad]], ", "))",
    )
    return ch[.!bad], method
end

"""
    channel_reject(obj; <keyword arguments>)

Detect bad channels using one or more artifact-detection methods.

Each method flags channels in each epoch; a channel is marked bad if any of the selected methods flags it in at least a fraction `tc` of the epochs (for a continuous recording, in its only epoch). The returned mask has one entry per *selected* channel.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Union{Symbol, Vector{Symbol}}=[:flat, :amp, :p2p]`: one or more detection methods (see below): `:flat`, `:rmse`, `:rmsd`, `:euclid`, `:var`, `:p2p`, `:tkeo`, `:kurt`, `:z`, `:ransac`, `:amp`, `:imp`; default: flat signal, amplitude and jumps (peak-to-peak amplitude)
- `w::Int64=sr(obj)`: window length in samples (default = 1 s), used by `:flat`, `:p2p` and `:ransac`
- `flat_tol::Float64=0.1`: a window is flat if the standard deviation of the signal in it is < `flat_tol` (signal units)
- `flat_fr::Float64=0.3`: a channel is flat if more than this fraction of its windows is flat
- `p::Float64=0.99`: `:z` flags only channels with more than `1 - p` of outlying samples
- `tc::Float64=0.2`: fraction of epochs in which a channel must be flagged to be marked bad
- `tkeo_method::Symbol=:pow`: TKEO variant; see `tkeo()` for options
- `z::Real=3.5`: robust z-score threshold of the statistical methods (and of outlying samples in `:z`); must be > 0
- `ransac_r::Float64=0.6`: `:ransac` flags only channels whose correlation with the signal predicted from their neighbors is below `ransac_r`
- `ransac_tr::Float64=0.4`: not used (kept for compatibility)
- `ransac_t::Float64=100.0`: not used (kept for compatibility)
- `amp_t::Real=400.0`: amplitude threshold (signal units); channels with `|signal| > amp_t` are flagged
- `imp_t::Real=50.0`: impedance threshold (kΩ) of `:imp`; must be > 0. The accepted impedance depends on the electrodes and the amplifier: usually 5–10 kΩ for passive gel electrodes, about 25 kΩ for active electrodes, 50–100 kΩ for saline nets with high-impedance amplifiers

# Detection methods

The statistical methods compute a statistic for each channel and epoch and flag channels whose robust z-score (median/MAD, computed across the channels of each epoch) exceeds `z`; they (and `:ransac`) need at least 3 channels:

- `:var`: variance (log); flags both high (noise, artifacts) and low (flat, bridged, disconnected) variance
- `:p2p`: largest peak-to-peak amplitude in windows of `w` samples (log): jumps, pops, large artifacts
- `:kurt`: kurtosis: spiky signals (electrode pops, spikes)
- `:tkeo`: mean Teager-Kaiser energy (log): high-frequency activity (muscle, noise)
- `:rmse`: RMS deviation from the median signal of all channels (log): channels different from the others
- `:rmsd`: as `:rmse`, ignoring a constant offset
- `:euclid`: as `:rmse`, Euclidean distance
- `:z`: fraction of outlying samples (robust z-score within the channel > `z`), which must also exceed `1 - p`: spikes, pops, bursts of artifacts

The other methods use absolute criteria:

- `:flat`: more than `flat_fr` of windows with SD < `flat_tol`: disconnected, saturated channels
- `:amp`: `|signal| > amp_t` (the signal should be filtered, e.g. high-pass, so that DC offsets do not exceed the threshold)
- `:ransac`: correlation with the signal predicted from the 3 nearest channels (inverse-distance weighted mean; median over windows of `w` samples) is abnormally low compared with the other channels (robust z-score < `-z`) and below `ransac_r`; requires channel locations
- `:imp`: impedance of the electrode > `imp_t`; does not use the signal. The impedances (`obj.header.recording[:impedance]`, kΩ) are imported from EGI MFF, Neuroscan CNT, BrainVision, Curry, GDF, NWB, BIDS and FieldTrip files that contain them. Channels of unknown impedance (`NaN`) are not flagged; if all selected channels are of unknown impedance, an error is thrown. The impedance was measured once, usually before the recording: combine `:imp` with other methods to detect electrodes that got worse later

# Returns

- `Vector{Bool}`: bad-channel mask (length = number of selected channels); `true` = bad

# See also

`epoch_reject()`, `segment_reject()`, `sphinterpolate_channel()`, `delete_channel()`

# Examples

```julia
bad = channel_reject(eeg; ch = "eeg")
bad = channel_reject(eeg; ch = "eeg", method = [:flat, :var, :kurt], z = 5)
# labels of the bad channels
labels(eeg)[get_channel(eeg; ch = "eeg")][bad]
```
"""
function channel_reject(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Union{Symbol, Vector{Symbol}} = [:flat, :amp, :p2p],
    w::Int64 = sr(obj),
    flat_tol::Float64 = 0.1,
    flat_fr::Float64 = 0.3,
    p::Float64 = 0.99,
    tc::Float64 = 0.2,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    ransac_r::Float64 = 0.6,
    ransac_tr::Float64 = 0.4,
    ransac_t::Float64 = 100.0,
    amp_t::Real = 400.0,
    imp_t::Real = 50.0,
)::Vector{Bool}
    ch, method = _reject_check(obj, ch, method, p, tc, z, ransac_r, ransac_tr, w, imp_t)
    ch_n = length(ch)
    for m in method
        m in _REJECT_EVENTS && throw(
            ArgumentError(
                ":$m finds single artifacts, not bad channels; use epoch_reject() or segment_reject().",
            ),
        )
        m in (_REJECT_ROBUST..., :ransac) && ch_n < 3 &&
            throw(ArgumentError(":$m requires ≥ 3 channels."))
    end

    bc = falses(ch_n)
    for m in method
        _info("Using :$m method")
        if m === :imp
            # one value per channel, the same for all epochs
            bc .|= _reject_impedance(obj, ch, imp_t)
            continue
        end
        flags = _reject_flags(
            obj, ch, m;
            across = :channels, w = w, flat_tol = flat_tol, flat_fr = flat_fr, p = p,
            tkeo_method = tkeo_method, z = z, ransac_r = ransac_r,
            ransac_tr = ransac_tr,
            amp_t = amp_t,
        )
        # fraction of epochs in which the channel was flagged
        bc .|= vec(sum(flags; dims = 2)) ./ size(flags, 2) .>= max(tc, eps())
    end

    return collect(bc)
end

"""
    channel_reject!(obj; <keyword arguments>)

Detect bad channels using one or more artifact-detection methods and mark them in the `:bad_channel` field of the object header in-place.

Each method flags channels in each epoch; a channel is marked bad if any of the selected methods flags it in at least a fraction `tc` of the epochs (for a continuous recording, in its only epoch). The marks of the selected channels are replaced, those of the other channels are not changed.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method::Union{Symbol, Vector{Symbol}}=[:flat, :amp, :p2p]`: one or more detection methods (see below): `:flat`, `:rmse`, `:rmsd`, `:euclid`, `:var`, `:p2p`, `:tkeo`, `:kurt`, `:z`, `:ransac`, `:amp`, `:imp`; default: flat signal, amplitude and jumps (peak-to-peak amplitude)
- `w::Int64=sr(obj)`: window length in samples (default = 1 s), used by `:flat`, `:p2p` and `:ransac`
- `flat_tol::Float64=0.1`: a window is flat if the standard deviation of the signal in it is < `flat_tol` (signal units)
- `flat_fr::Float64=0.3`: a channel is flat if more than this fraction of its windows is flat
- `p::Float64=0.99`: `:z` flags only channels with more than `1 - p` of outlying samples
- `tc::Float64=0.2`: fraction of epochs in which a channel must be flagged to be marked bad
- `tkeo_method::Symbol=:pow`: TKEO variant; see `tkeo()` for options
- `z::Real=3.5`: robust z-score threshold of the statistical methods (and of outlying samples in `:z`); must be > 0
- `ransac_r::Float64=0.6`: `:ransac` flags only channels whose correlation with the signal predicted from their neighbors is below `ransac_r`
- `ransac_tr::Float64=0.4`: not used (kept for compatibility)
- `ransac_t::Float64=100.0`: not used (kept for compatibility)
- `amp_t::Real=400.0`: amplitude threshold (signal units); channels with `|signal| > amp_t` are flagged
- `imp_t::Real=50.0`: impedance threshold (kΩ) of `:imp`; must be > 0. The accepted impedance depends on the electrodes and the amplifier: usually 5–10 kΩ for passive gel electrodes, about 25 kΩ for active electrodes, 50–100 kΩ for saline nets with high-impedance amplifiers

# Detection methods

The statistical methods compute a statistic for each channel and epoch and flag channels whose robust z-score (median/MAD, computed across the channels of each epoch) exceeds `z`; they (and `:ransac`) need at least 3 channels:

- `:var`: variance (log); flags both high (noise, artifacts) and low (flat, bridged, disconnected) variance
- `:p2p`: largest peak-to-peak amplitude in windows of `w` samples (log): jumps, pops, large artifacts
- `:kurt`: kurtosis: spiky signals (electrode pops, spikes)
- `:tkeo`: mean Teager-Kaiser energy (log): high-frequency activity (muscle, noise)
- `:rmse`: RMS deviation from the median signal of all channels (log): channels different from the others
- `:rmsd`: as `:rmse`, ignoring a constant offset
- `:euclid`: as `:rmse`, Euclidean distance
- `:z`: fraction of outlying samples (robust z-score within the channel > `z`), which must also exceed `1 - p`: spikes, pops, bursts of artifacts

The other methods use absolute criteria:

- `:flat`: more than `flat_fr` of windows with SD < `flat_tol`: disconnected, saturated channels
- `:amp`: `|signal| > amp_t` (the signal should be filtered, e.g. high-pass, so that DC offsets do not exceed the threshold)
- `:ransac`: correlation with the signal predicted from the 3 nearest channels (inverse-distance weighted mean; median over windows of `w` samples) is abnormally low compared with the other channels (robust z-score < `-z`) and below `ransac_r`; requires channel locations
- `:imp`: impedance of the electrode > `imp_t`; does not use the signal. The impedances (`obj.header.recording[:impedance]`, kΩ) are imported from EGI MFF, Neuroscan CNT, BrainVision, Curry, GDF, NWB, BIDS and FieldTrip files that contain them. Channels of unknown impedance (`NaN`) are not flagged; if all selected channels are of unknown impedance, an error is thrown. The impedance was measured once, usually before the recording: combine `:imp` with other methods to detect electrodes that got worse later

# Returns

- `Nothing`

# See also

`epoch_reject()`, `segment_reject()`, `sphinterpolate_channel()`, `delete_channel()`

# Examples

```julia
channel_reject!(eeg; ch = "eeg")
channel_reject!(eeg; ch = "eeg", method = [:flat, :var, :kurt], z = 5)
# labels of the bad channels
labels(eeg)[eeg.header.recording[:bad_channel]]
```
"""
function channel_reject!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Union{Symbol, Vector{Symbol}} = [:flat, :amp, :p2p],
    w::Int64 = sr(obj),
    flat_tol::Float64 = 0.1,
    flat_fr::Float64 = 0.3,
    p::Float64 = 0.99,
    tc::Float64 = 0.2,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    ransac_r::Float64 = 0.6,
    ransac_tr::Float64 = 0.4,
    ransac_t::Float64 = 100.0,
    amp_t::Real = 400.0,
    imp_t::Real = 50.0,
)::Nothing
    bc = channel_reject(
        obj;
        ch = ch,
        method = method,
        w = w,
        flat_tol = flat_tol,
        flat_fr = flat_fr,
        p = p,
        tc = tc,
        tkeo_method = tkeo_method,
        z = z,
        ransac_r = ransac_r,
        ransac_tr = ransac_tr,
        ransac_t = ransac_t,
        amp_t = amp_t,
        imp_t = imp_t,
    )
    obj.header.recording[:bad_channel][get_channel(obj; ch = ch)] = bc
    _history!(
        obj,
        "channel_reject!",
        (;
            ch,
            method,
            w,
            flat_tol,
            flat_fr,
            p,
            tc,
            tkeo_method,
            z,
            ransac_r,
            ransac_tr,
            ransac_t,
            amp_t,
            imp_t,
        ),
    )

    return nothing
end

"""
    epoch_reject(obj; <keyword arguments>)

Detect bad epochs using one or more artifact-detection methods.

Each method flags channels in each epoch; an epoch is marked bad if at least `nbad` channels are flagged in it by any of the selected methods. The statistical methods compare each epoch with the other epochs of the same channel (robust z-score across epochs), so that channels with naturally larger or smaller signals are not penalized.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method`: as in `channel_reject()`, also `:mwp2p`, `:step`, `:diff` and `:blink`
- `w`, `flat_tol`, `flat_fr`, `p`, `tc`, `tkeo_method`, `z`, `ransac_r`, `ransac_tr`, `ransac_t`, `amp_t`, `imp_t`: as in `channel_reject()`; `tc` is not used
- `mw::Real=0.2`: length of the moving window in seconds of `:mwp2p` and `:step`
- `mw_step::Real=0.01`: step of the moving window in seconds (both are rounded down to samples)
- `p2p_t::Real=100.0`: `:mwp2p`: peak-to-peak amplitude threshold (signal units)
- `step_t::Real=30.0`: `:step`: threshold of the change of the mean (signal units)
- `diff_t::Real=50.0`: `:diff`: threshold of the difference of consecutive samples (signal units)
- `blink_w::Real=0.4`: `:blink`: duration of a blink in seconds
- `blink_r::Real=0.6`: `:blink`: minimum correlation with the shape of a blink
- `blink_t::Real=50.0`: `:blink`: minimum amplitude of a blink (signal units); 0: any
- `nbad::Int64=1`: minimum number of flagged channels to mark an epoch as bad; must be in `[1, number of selected channels]` (without the channels left out by `:imp`)
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: tested part of the epochs in seconds (epoch time), e.g. `(-0.2, 0.2)` to find the blinks during the stimulus (`:blink`: the peak of the blink is in this part); `nothing`: whole epochs

# Detection methods

As in `channel_reject()`; the statistical methods need at least 3 epochs. `:z` flags epochs in which more than `1 - p` of the samples of a channel are outlying (robust z-score > `z`, computed from all epochs of the channel).

Methods finding single artifacts, for epochs and segments only (not in `channel_reject()`), with absolute thresholds:

- `:mwp2p`: peak-to-peak amplitude in a window of `mw` seconds, moved by `mw_step`, > `p2p_t`: blinks and other large deflections. Slow drifts are ignored, unlike in the peak-to-peak amplitude of the whole epoch
- `:step`: difference of the mean amplitudes of the two halves of a window of `mw` seconds, moved by `mw_step`, > `step_t`: saccades in the horizontal EOG (about 16 μV for each degree in the bipolar HEOG), electrode jumps
- `:diff`: difference of two consecutive samples > `diff_t`: spikes, pops; the difference depends on the sampling rate
- `:blink`: a deflection with the shape of a blink (`blink_w`, `blink_r`), upward or downward, with an amplitude > `blink_t`, for the vertical EOG (or a frontal channel); also blinks cut by the edges of the epoch (a step or a steep drift at the edge cannot be distinguished from them). High-frequency noise lowers the correlation: filter the signal (e.g. low-pass, 30 Hz) before

Use them for the channels where the artifact is expected, in separate calls of `epoch_reject!()`, e.g. `:blink` for the VEOG and `:step` for the HEOG.

`:imp` is different: the impedance is one value per channel, so it cannot distinguish the epochs. Channels with impedance > `imp_t` are left out of the detection by the other methods, so that one bad electrode does not reject all epochs; `:imp` must be combined with at least one other method, e.g. `method = [:flat, :amp, :p2p, :imp]`.

With many channels and `nbad = 1`, the statistical methods are sensitive: the robust z-scores of e.g. kurtosis have heavy tails, so spiky but artifact-free epochs may be flagged. Increase `z` or `nbad` to make the detection stricter.

# Returns

- `Vector{Int64}`: sorted indices of bad epochs

# See also

`channel_reject()`, `segment_reject()`, `artifact_table()`, `delete_epoch()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
bad = epoch_reject(e; ch = "eeg", method = [:flat, :amp], amp_t = 150)
e = delete_epoch(e; ep = bad)
```
"""
function epoch_reject(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Union{Symbol, Vector{Symbol}} = [:flat, :amp, :p2p],
    w::Int64 = sr(obj),
    flat_tol::Float64 = 0.1,
    flat_fr::Float64 = 0.3,
    p::Float64 = 0.99,
    tc::Float64 = 0.2,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    ransac_r::Float64 = 0.6,
    ransac_tr::Float64 = 0.4,
    ransac_t::Float64 = 100.0,
    amp_t::Real = 400.0,
    imp_t::Real = 50.0,
    mw::Real = 0.2,
    mw_step::Real = 0.01,
    p2p_t::Real = 100.0,
    step_t::Real = 30.0,
    diff_t::Real = 50.0,
    blink_w::Real = 0.4,
    blink_r::Real = 0.6,
    blink_t::Real = 50.0,
    nbad::Int64 = 1,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
)::Vector{Int64}
    return _epoch_reject(
        obj;
        ch, method, w, flat_tol, flat_fr, p, tc, tkeo_method, z, ransac_r, ransac_tr, amp_t,
        imp_t, mw, mw_step, p2p_t, step_t, diff_t, blink_w, blink_r, blink_t, nbad, tlim,
    ).ep
end

# epoch_reject(): numbers of the bad epochs and their artifacts ("method:channel", see
# `_artifacts()`), only of the methods that marked the epoch as bad
function _epoch_reject(
    obj::NA.NEURO;
    ch, method, w, flat_tol, flat_fr, p, tc, tkeo_method, z, ransac_r, ransac_tr, amp_t,
    imp_t, mw, mw_step, p2p_t, step_t, diff_t, blink_w, blink_r, blink_t, nbad, tlim,
)::@NamedTuple{ep::Vector{Int64}, artifacts::Vector{Vector{String}}}
    ch, method = _reject_check(obj, ch, method, p, tc, z, ransac_r, ransac_tr, w, imp_t)
    ch, method = _reject_drop_impedance(obj, ch, method, imp_t)
    ch_n = length(ch)
    nbad >= 1 || throw(ArgumentError("nbad must be ≥ 1."))
    nbad <= ch_n || throw(ArgumentError("nbad must be ≤ $ch_n (number of channels)."))
    for m in method
        m in _REJECT_ROBUST && nepochs(obj) < 3 &&
            throw(ArgumentError(":$m requires ≥ 3 epochs."))
        m in (:rmse, :rmsd, :euclid, :ransac) && ch_n < 3 &&
            throw(ArgumentError(":$m requires ≥ 3 channels."))
    end

    # tested part of the epochs
    t_idx =
        isnothing(tlim) ? (1:epoch_len(obj)) :
        findall(t -> tlim[1] <= t <= tlim[2], obj.epoch_time)
    length(t_idx) >= 2 ||
        throw(ArgumentError("tlim must contain ≥ 2 samples of the epochs."))
    ev = _reject_events_check(
        method, epoch_len(obj), t_idx, sr(obj);
        mw, mw_step, p2p_t, step_t, diff_t, blink_w, blink_r, blink_t,
    )

    clabels = labels(obj)[ch]
    be = falses(nepochs(obj))
    art = [String[] for _ in be]
    for m in method
        _info("Using :$m method")
        flags = _reject_flags(
            obj, ch, m;
            across = :epochs, w = w, flat_tol = flat_tol, flat_fr = flat_fr, p = p,
            tkeo_method = tkeo_method, z = z, ransac_r = ransac_r,
            ransac_tr = ransac_tr,
            amp_t = amp_t, ev = ev,
            # (:blink: the peak is in `tlim`, the shape is compared in the whole epoch)
            data = isnothing(tlim) || m === :blink ? nothing :
                   @view(obj.data[ch, t_idx, :]),
        )
        for ep_idx in findall(vec(sum(flags; dims = 1)) .>= nbad)
            be[ep_idx] = true
            append!(art[ep_idx], "$m:" .* clabels[@view(flags[:, ep_idx])])
        end
    end

    ep = findall(be)
    return (; ep, artifacts = art[ep])
end

"""
    epoch_reject!(obj; <keyword arguments>)

Detect bad epochs using one or more artifact-detection methods and mark them in the `reject` column of the epoch metadata (`obj.epochs`) in-place. Epochs marked before stay marked (e.g. by a previous run with other channels or methods); to clear the marks use `obj.epochs.reject .= false`.

The column `artifacts` of the epoch metadata lists why each epoch was rejected: the methods and channels, e.g. `"blink:VEOG;step:HEOG"` (`"BAD"`: a bad segment), see `artifact_table()`.

Each method flags channels in each epoch; an epoch is marked bad if at least `nbad` channels are flagged in it by any of the selected methods. The statistical methods compare each epoch with the other epochs of the same channel (robust z-score across epochs), so that channels with naturally larger or smaller signals are not penalized.

Epochs that contain a bad segment (a marker of type `"BAD"`, e.g. marked in the interactive signal plot) are also marked, if the marker applies to all channels or to at least one of the channels `ch`.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `method`: `Symbol[]`: no detection, only the bad segments are used; otherwise as in `epoch_reject()`
- `w`, `flat_tol`, `flat_fr`, `p`, `tc`, `tkeo_method`, `z`, `ransac_r`, `ransac_tr`, `ransac_t`, `amp_t`, `imp_t`: as in `channel_reject()`; `tc` is not used
- `mw::Real=0.2`: length of the moving window in seconds of `:mwp2p` and `:step`
- `mw_step::Real=0.01`: step of the moving window in seconds (both are rounded down to samples)
- `p2p_t::Real=100.0`: `:mwp2p`: peak-to-peak amplitude threshold (signal units)
- `step_t::Real=30.0`: `:step`: threshold of the change of the mean (signal units)
- `diff_t::Real=50.0`: `:diff`: threshold of the difference of consecutive samples (signal units)
- `blink_w::Real=0.4`: `:blink`: duration of a blink in seconds
- `blink_r::Real=0.6`: `:blink`: minimum correlation with the shape of a blink
- `blink_t::Real=50.0`: `:blink`: minimum amplitude of a blink (signal units); 0: any
- `nbad::Int64=1`: minimum number of flagged channels to mark an epoch as bad; must be in `[1, number of selected channels]` (without the channels left out by `:imp`)
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: tested part of the epochs in seconds (epoch time), e.g. `(-0.2, 0.2)` to find the blinks during the stimulus (`:blink`: the peak of the blink is in this part); `nothing`: whole epochs
- `bad_markers::Bool=true`: if `true`, mark the epochs that contain a bad segment

# Detection methods

As in `channel_reject()`; the statistical methods need at least 3 epochs. `:z` flags epochs in which more than `1 - p` of the samples of a channel are outlying (robust z-score > `z`, computed from all epochs of the channel).

Methods finding single artifacts, for epochs and segments only (not in `channel_reject()`), with absolute thresholds:

- `:mwp2p`: peak-to-peak amplitude in a window of `mw` seconds, moved by `mw_step`, > `p2p_t`: blinks and other large deflections. Slow drifts are ignored, unlike in the peak-to-peak amplitude of the whole epoch
- `:step`: difference of the mean amplitudes of the two halves of a window of `mw` seconds, moved by `mw_step`, > `step_t`: saccades in the horizontal EOG (about 16 μV for each degree in the bipolar HEOG), electrode jumps
- `:diff`: difference of two consecutive samples > `diff_t`: spikes, pops; the difference depends on the sampling rate
- `:blink`: a deflection with the shape of a blink (`blink_w`, `blink_r`), upward or downward, with an amplitude > `blink_t`, for the vertical EOG (or a frontal channel); also blinks cut by the edges of the epoch (a step or a steep drift at the edge cannot be distinguished from them). High-frequency noise lowers the correlation: filter the signal (e.g. low-pass, 30 Hz) before

Use them for the channels where the artifact is expected, in separate calls of `epoch_reject!()`, e.g. `:blink` for the VEOG and `:step` for the HEOG.

`:imp` is different: the impedance is one value per channel, so it cannot distinguish the epochs. Channels with impedance > `imp_t` are left out of the detection by the other methods, so that one bad electrode does not reject all epochs; `:imp` must be combined with at least one other method, e.g. `method = [:flat, :amp, :p2p, :imp]`.

With many channels and `nbad = 1`, the statistical methods are sensitive: the robust z-scores of e.g. kurtosis have heavy tails, so spiky but artifact-free epochs may be flagged. Increase `z` or `nbad` to make the detection stricter.

# Returns

- `Nothing`

# See also

`channel_reject()`, `segment_reject()`, `artifact_table()`, `delete_epoch()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
epoch_reject!(e; ch = "eeg", method = [:flat, :amp], amp_t = 150)
# blinks and saccades
epoch_reject!(e; ch = "VEOG", method = :blink)
epoch_reject!(e; ch = "HEOG", method = :step, step_t = 32)
artifact_table(e)
# only the epochs that contain bad segments
epoch_reject!(e; ch = "eeg", method = Symbol[])
# delete the marked epochs
delete_epoch!(e; ep = findall(e.epochs.reject))
```
"""
function epoch_reject!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    method::Union{Symbol, Vector{Symbol}} = [:flat, :amp, :p2p],
    w::Int64 = sr(obj),
    flat_tol::Float64 = 0.1,
    flat_fr::Float64 = 0.3,
    p::Float64 = 0.99,
    tc::Float64 = 0.2,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    ransac_r::Float64 = 0.6,
    ransac_tr::Float64 = 0.4,
    ransac_t::Float64 = 100.0,
    amp_t::Real = 400.0,
    imp_t::Real = 50.0,
    mw::Real = 0.2,
    mw_step::Real = 0.01,
    p2p_t::Real = 100.0,
    step_t::Real = 30.0,
    diff_t::Real = 50.0,
    blink_w::Real = 0.4,
    blink_r::Real = 0.6,
    blink_t::Real = 50.0,
    nbad::Int64 = 1,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    bad_markers::Bool = true,
)::Nothing
    # no detection method: only the bad segments are used
    no_det = method isa AbstractVector && isempty(method)
    no_det && !bad_markers &&
        throw(ArgumentError("method must not be empty if bad_markers is false."))
    det =
        no_det ? (; ep = Int64[], artifacts = Vector{String}[]) :
        _epoch_reject(
            obj;
            ch, method, w, flat_tol, flat_fr, p, tc, tkeo_method, z, ransac_r, ransac_tr,
            amp_t, imp_t, mw, mw_step, p2p_t, step_t, diff_t, blink_w, blink_r, blink_t,
            nbad, tlim,
        )
    # epochs with a bad segment of all channels or of the selected channels
    bm =
        bad_markers ? _bad_marker_epochs(obj, labels(obj)[get_channel(obj; ch = ch)]) :
        Int64[]
    !isempty(bm) && _info("$(length(bm)) epoch(s) contain bad segments (BAD markers)")
    be = sort(unique(vcat(det.ep, bm)))
    obj.epochs = copy(_epochs_table(obj))
    # artifacts, added to those found before (epochs unmarked in the meantime: replaced)
    art = _artifacts(obj.epochs)
    foreach(empty!, @view(art[.!obj.epochs.reject]))
    foreach((ep, x) -> append!(art[ep], x), det.ep, det.artifacts)
    foreach(ep -> push!(art[ep], "BAD"), bm)
    obj.epochs[!, :artifacts] = join.(unique.(art), ";")
    obj.epochs[be, :reject] .= true
    _info(
        "$(length(be)) epoch(s) marked as rejected ($(count(obj.epochs.reject)) in total)",
    )
    _history!(
        obj,
        "epoch_reject!",
        (;
            ch,
            method,
            nbad,
            bad_markers,
            w,
            flat_tol,
            flat_fr,
            p,
            tc,
            tkeo_method,
            z,
            ransac_r,
            ransac_tr,
            ransac_t,
            amp_t,
            imp_t,
            mw,
            mw_step,
            p2p_t,
            step_t,
            diff_t,
            blink_w,
            blink_r,
            blink_t,
            tlim,
        ),
    )

    return nothing
end

"""
    segment_reject(obj; <keyword arguments>)

Detect bad segments of a continuous recording using one or more artifact-detection methods.

The recording is divided into consecutive segments of `seg_len` seconds (the last segment ends at the end of the recording, overlapping the previous one if the recording length is not a multiple of `seg_len`), which are tested as the epochs in `epoch_reject()`: each method flags channels in each segment; a segment is bad if at least `nbad` channels are flagged in it by any of the selected methods. The statistical methods compare each segment with the other segments of the same channel (robust z-score across segments). Consecutive bad segments are merged.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (continuous, 1 epoch)
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `seg_len::Real=1.0`: segment length in seconds
- `method::Union{Symbol, Vector{Symbol}}=[:flat, :amp, :p2p]`: one or more detection methods, as in `epoch_reject()`
- `w::Int64=sr(obj)`: window length in samples (default = 1 s), used by `:flat`, `:p2p` and `:ransac`; a window longer than `seg_len` is the whole segment
- `flat_tol`, `flat_fr`, `p`, `tkeo_method`, `z`, `ransac_r`, `amp_t`, `imp_t`: as in `channel_reject()`; `flat_fr` is the fraction of flat windows within a segment
- `mw::Real=0.2`: length of the moving window in seconds of `:mwp2p` and `:step`
- `mw_step::Real=0.01`: step of the moving window in seconds (both are rounded down to samples)
- `p2p_t::Real=100.0`: `:mwp2p`: peak-to-peak amplitude threshold (signal units)
- `step_t::Real=30.0`: `:step`: threshold of the change of the mean (signal units)
- `diff_t::Real=50.0`: `:diff`: threshold of the difference of consecutive samples (signal units)
- `blink_w::Real=0.4`: `:blink`: duration of a blink in seconds
- `blink_r::Real=0.6`: `:blink`: minimum correlation with the shape of a blink
- `blink_t::Real=50.0`: `:blink`: minimum amplitude of a blink (signal units); 0: any
- `nbad::Int64=1`: minimum number of flagged channels to mark a segment as bad; must be in `[1, number of selected channels]` (without the channels left out by `:imp`)

# Detection methods

As in `epoch_reject()` (`:imp` leaves the channels with high impedance out); the statistical methods need at least 3 segments. Each channel of each segment is tested, so with long recordings and many channels the statistical methods also flag some artifact-free segments (`:p2p` a few, `:kurt`, `:tkeo` and `:var` many more); increase `z` or `nbad` to make the detection stricter. `:amp` (absolute threshold) needs a signal without DC offsets (e.g. high-pass filtered). `:mwp2p`, `:step`, `:diff` and `:blink` find single artifacts, see `epoch_reject()`; an artifact at the border of two segments may be missed.

# Returns

- `DataFrame`: bad segments, with columns `:start` (s), `:length` (s) and `:channel` (labels of the channels flagged in the segment)

# See also

`channel_reject()`, `epoch_reject()`, `trim()`

# Examples

```julia
seg = segment_reject(eeg; ch = "eeg", method = [:flat, :amp], amp_t = 150)
```
"""
function segment_reject(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    seg_len::Real = 1.0,
    method::Union{Symbol, Vector{Symbol}} = [:flat, :amp, :p2p],
    w::Int64 = sr(obj),
    flat_tol::Float64 = 0.1,
    flat_fr::Float64 = 0.3,
    p::Float64 = 0.99,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    ransac_r::Float64 = 0.6,
    amp_t::Real = 400.0,
    imp_t::Real = 50.0,
    mw::Real = 0.2,
    mw_step::Real = 0.01,
    p2p_t::Real = 100.0,
    step_t::Real = 30.0,
    diff_t::Real = 50.0,
    blink_w::Real = 0.4,
    blink_r::Real = 0.6,
    blink_t::Real = 50.0,
    nbad::Int64 = 1,
)::DataFrame
    # validate
    nepochs(obj) == 1 ||
        throw(
            ArgumentError(
                "segment_reject() requires a continuous object; use epoch_reject().",
            ),
        )
    ch, method = _reject_check(obj, ch, method, p, 0.5, z, ransac_r, 0.5, w, imp_t)
    ch, method = _reject_drop_impedance(obj, ch, method, imp_t)
    ch_n = length(ch)
    nbad >= 1 || throw(ArgumentError("nbad must be ≥ 1."))
    nbad <= ch_n || throw(ArgumentError("nbad must be ≤ $ch_n (number of channels)."))
    fs = sr(obj)
    n = epoch_len(obj)
    l = round(Int64, seg_len * fs)
    l >= 2 || throw(ArgumentError("seg_len must be ≥ $(2 / fs) s (2 samples)."))
    l <= n || throw(ArgumentError("seg_len must be ≤ $(n / fs) s (signal length)."))

    # segments: consecutive, the last one ends at the end of the signal
    seg = [i:(i + l - 1) for i = 1:l:(n - l + 1)]
    last(seg[end]) < n && push!(seg, (n - l + 1):n)
    seg_n = length(seg)
    ev = _reject_events_check(
        method, l, 1:l, fs;
        mw, mw_step, p2p_t, step_t, diff_t, blink_w, blink_r, blink_t,
    )
    for m in method
        m in _REJECT_ROBUST && seg_n < 3 &&
            throw(ArgumentError(":$m requires ≥ 3 segments."))
        m in (:rmse, :rmsd, :euclid, :ransac) && ch_n < 3 &&
            throw(ArgumentError(":$m requires ≥ 3 channels."))
    end
    x = Array{eltype(obj.data), 3}(undef, ch_n, l, seg_n)
    for (seg_idx, r) in enumerate(seg)
        x[:, :, seg_idx] = @view(obj.data[ch, r, 1])
    end

    # flagged channels × segments
    bs = falses(ch_n, seg_n)
    for m in method
        _info("Using :$m method")
        flags = _reject_flags(
            obj, ch, m;
            across = :epochs, w = w, flat_tol = flat_tol, flat_fr = flat_fr, p = p,
            tkeo_method = tkeo_method, z = z, ransac_r = ransac_r, ransac_tr = 0.5,
            amp_t = amp_t, data = x, ev = ev,
        )
        bs .|= flags
    end
    bad = vec(sum(bs; dims = 1)) .>= nbad

    # consecutive (or overlapping) bad segments are merged
    clabels = labels(obj)[ch]
    t_end = obj.time_pts[end]
    df = DataFrame(:start => Float64[], :length => Float64[], :channel => Vector{String}[])
    seg_idx = 1
    while seg_idx <= seg_n
        if !bad[seg_idx]
            seg_idx += 1
            continue
        end
        last_idx = seg_idx
        while last_idx < seg_n && bad[last_idx + 1]
            last_idx += 1
        end
        s1 = first(seg[seg_idx])
        s2 = last(seg[last_idx])
        t1 = (s1 - 1) / fs
        flagged = vec(any(@view(bs[:, seg_idx:last_idx]); dims = 2))
        push!(df, (t1, min((s2 - s1 + 1) / fs, t_end - t1), clabels[flagged]))
        seg_idx = last_idx + 1
    end
    _info(
        "$(DataFrames.nrow(df)) bad segment(s), $(round(sum(df.length); digits = 2)) s in total",
    )

    return df
end

"""
    segment_reject!(obj; <keyword arguments>)

Detect bad segments of a continuous recording using one or more artifact-detection methods and add them as markers of type `"BAD"` (value `"auto"`) in-place.

The recording is divided into consecutive segments of `seg_len` seconds (the last segment ends at the end of the recording, overlapping the previous one if the recording length is not a multiple of `seg_len`), which are tested as the epochs in `epoch_reject()`: each method flags channels in each segment; a segment is bad if at least `nbad` channels are flagged in it by any of the selected methods. The statistical methods compare each segment with the other segments of the same channel (robust z-score across segments). Consecutive bad segments are merged.

The bad segments are used like those marked manually: with `exclude_bad_segments = true`, `epoch()` skips the epochs overlapping them and the analyses of continuous signals (e.g. `psd()`, `band_power()`) leave them out; `epoch_reject!()` marks the epochs containing them as rejected; they are shown in the signal plot and can be edited in the interactive plot. Markers identical to existing ones (e.g. added by a previous run) are not added again.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (continuous, 1 epoch); modified in-place
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `seg_len::Real=1.0`: segment length in seconds
- `method::Union{Symbol, Vector{Symbol}}=[:flat, :amp, :p2p]`: one or more detection methods, as in `epoch_reject()`
- `w::Int64=sr(obj)`: window length in samples (default = 1 s), used by `:flat`, `:p2p` and `:ransac`; a window longer than `seg_len` is the whole segment
- `flat_tol`, `flat_fr`, `p`, `tkeo_method`, `z`, `ransac_r`, `amp_t`, `imp_t`: as in `channel_reject()`; `flat_fr` is the fraction of flat windows within a segment
- `mw::Real=0.2`: length of the moving window in seconds of `:mwp2p` and `:step`
- `mw_step::Real=0.01`: step of the moving window in seconds (both are rounded down to samples)
- `p2p_t::Real=100.0`: `:mwp2p`: peak-to-peak amplitude threshold (signal units)
- `step_t::Real=30.0`: `:step`: threshold of the change of the mean (signal units)
- `diff_t::Real=50.0`: `:diff`: threshold of the difference of consecutive samples (signal units)
- `blink_w::Real=0.4`: `:blink`: duration of a blink in seconds
- `blink_r::Real=0.6`: `:blink`: minimum correlation with the shape of a blink
- `blink_t::Real=50.0`: `:blink`: minimum amplitude of a blink (signal units); 0: any
- `nbad::Int64=1`: minimum number of flagged channels to mark a segment as bad; must be in `[1, number of selected channels]` (without the channels left out by `:imp`)
- `ch_markers::Bool=false`: if `true`, each marker applies to the channels flagged in the segment; if `false`, to all channels

# Detection methods

As in `epoch_reject()` (`:imp` leaves the channels with high impedance out); the statistical methods need at least 3 segments. Each channel of each segment is tested, so with long recordings and many channels the statistical methods also flag some artifact-free segments (`:p2p` a few, `:kurt`, `:tkeo` and `:var` many more); increase `z` or `nbad` to make the detection stricter. `:amp` (absolute threshold) needs a signal without DC offsets (e.g. high-pass filtered). `:mwp2p`, `:step`, `:diff` and `:blink` find single artifacts, see `epoch_reject()`; an artifact at the border of two segments may be missed.

# Returns

- `Nothing`

# See also

`channel_reject()`, `epoch_reject()`, `trim()`

# Examples

```julia
segment_reject!(eeg; ch = "eeg", method = [:flat, :amp], amp_t = 150)
# epochs without the bad segments
e = epoch(eeg; ep_len = 2, exclude_bad_segments = true)
```
"""
function segment_reject!(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    seg_len::Real = 1.0,
    method::Union{Symbol, Vector{Symbol}} = [:flat, :amp, :p2p],
    w::Int64 = sr(obj),
    flat_tol::Float64 = 0.1,
    flat_fr::Float64 = 0.3,
    p::Float64 = 0.99,
    tkeo_method::Symbol = :pow,
    z::Real = 3.5,
    ransac_r::Float64 = 0.6,
    amp_t::Real = 400.0,
    imp_t::Real = 50.0,
    mw::Real = 0.2,
    mw_step::Real = 0.01,
    p2p_t::Real = 100.0,
    step_t::Real = 30.0,
    diff_t::Real = 50.0,
    blink_w::Real = 0.4,
    blink_r::Real = 0.6,
    blink_t::Real = 50.0,
    nbad::Int64 = 1,
    ch_markers::Bool = false,
)::Nothing
    df = segment_reject(
        obj;
        ch = ch,
        seg_len = seg_len,
        method = method,
        w = w,
        flat_tol = flat_tol,
        flat_fr = flat_fr,
        p = p,
        tkeo_method = tkeo_method,
        z = z,
        ransac_r = ransac_r,
        amp_t = amp_t,
        imp_t = imp_t,
        mw, mw_step, p2p_t, step_t, diff_t, blink_w, blink_r, blink_t,
        nbad = nbad,
    )
    m = obj.markers
    added = 0
    for r in eachrow(df)
        mch = ch_markers ? r[:channel] : String[]
        any(
            i ->
                m[i, :type] == "BAD" && m[i, :value] == "auto" &&
                m[i, :start] == r[:start] &&
                m[i, :length] == r[:length] && sort(m[i, :channel]) == sort(mch),
            1:DataFrames.nrow(m),
        ) && continue
        _markers_push!(
            obj.markers,
            (
                type = "BAD",
                start = r[:start],
                length = r[:length],
                value = "auto",
                channel = mch,
            ),
        )
        added += 1
    end
    sort!(obj.markers, :start)
    _info("$added BAD marker(s) added")
    _history!(
        obj,
        "segment_reject!",
        (;
            ch,
            seg_len,
            method,
            w,
            flat_tol,
            flat_fr,
            p,
            tkeo_method,
            z,
            ransac_r,
            amp_t,
            imp_t,
            mw,
            mw_step,
            p2p_t,
            step_t,
            diff_t,
            blink_w,
            blink_r,
            blink_t,
            nbad,
            ch_markers,
        ),
    )

    return nothing
end
