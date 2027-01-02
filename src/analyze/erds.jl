export erds
export erds_tf

# event-related desynchronization/synchronization (ERD/ERS, Pfurtscheller & Lopes da Silva
# 1999): the power of the epochs averaged over the trials, as the change (in %) from the
# mean power of a reference (baseline) interval: ERD/ERS = (A - R) / R × 100, A: power at
# a time point, R: mean power of the baseline; negative values: ERD (power decrease),
# positive values: ERS (power increase)

# epochs of the trials: of averaged objects the epochs after the average (epoch 1)
function _erds_epochs(obj::NA.NEURO)::Vector{Int64}
    ep = _is_avg(obj) ? collect(2:nepochs(obj)) : collect(1:nepochs(obj))
    length(ep) >= 2 || throw(ArgumentError("ERD/ERS requires ≥ 2 epochs (trials)."))
    return ep
end

# indices of the baseline `bl` (seconds) in the time points `t`
function _erds_bl(bl::Tuple{Real, Real}, t::AbstractVector)::Vector{Int64}
    bl[1] < bl[2] || throw(ArgumentError("bl must contain two strictly ascending values."))
    bi = findall(x -> bl[1] <= x <= bl[2], t)
    isempty(bi) && throw(
        ArgumentError(
            "Baseline $bl contains no time points (time: $(round(t[1]; digits = 3))–$(round(t[end]; digits = 3)) s).",
        ),
    )
    return bi
end

# ERD/ERS (%) of the mean power `A` (frequency × time) relative to the mean of the
# baseline time points `bi` at each frequency
function _erds_pct(A::AbstractMatrix, bi::AbstractVector{<:Integer})::Matrix{Float64}
    R = mean(@view(A[:, bi]); dims = 2)
    return (A ./ R .- 1) .* 100
end

# indices of the time points `t` in `tlim` (seconds); `nothing`: all time points
function _erds_tlim(
    tlim::Union{Nothing, Tuple{Real, Real}},
    t::AbstractVector,
)::Vector{Int64}
    isnothing(tlim) && return collect(eachindex(t))
    _check_tuple(tlim, (t[1], t[end]), "tlim")
    ti = findall(x -> tlim[1] <= x <= tlim[2], t)
    isempty(ti) && throw(ArgumentError("tlim $tlim contains no time points."))
    return ti
end

# power (time × trial) of the filtered trials `x`, mirrored at both ends (the mirrored parts are
# removed)
function _erds_power!(
    P::AbstractMatrix{Float64},
    x::AbstractMatrix{Float64},
    method::Symbol,
)::Nothing
    nt = size(P, 1)
    @inbounds for k in axes(P, 2)
        if method === :filter
            @views P[:, k] .= x[(nt + 1):(2 * nt), k] .^ 2
        else
            c = _hilbert(@view(x[:, k]))
            @views P[:, k] .= abs2.(c[(nt + 1):(2 * nt)])
        end
    end
    return nothing
end

# moving average of `x` over `n` samples (centered; shorter windows at the edges)
function _erds_smooth(x::AbstractVector, n::Int64)::Vector{Float64}
    n <= 1 && return Vector{Float64}(x)
    l = length(x)
    c = [0.0; cumsum(x)]
    h1 = (n - 1) ÷ 2
    h2 = n - 1 - h1
    y = zeros(l)
    @inbounds for i = 1:l
        a = max(1, i - h1)
        b = min(l, i + h2)
        y[i] = (c[b + 1] - c[a]) / (b - a + 1)
    end
    return y
end

"""
    _erds_boot(P, bi; nboot, rng)

Bootstrap test of the ERD/ERS of the single-trial powers `P` (frequency × time × trial): the trials are resampled with replacement `nboot` times and the ERD/ERS of each resample is computed (relative to the baseline `bi` of the same resample); the two-sided p-value at each point is `2 × (min(n(ERD/ERS ≤ 0), n(ERD/ERS ≥ 0)) + 1) / (nboot + 1)` (at most 1).

# Returns

- `Matrix{Float64}`: p-values (frequency × time)
"""
function _erds_boot(
    P::AbstractArray{<:Real, 3},
    bi::AbstractVector{<:Integer};
    nboot::Int64,
    rng::AbstractRNG,
)::Matrix{Float64}
    nf, nt, ne = size(P)
    M = reshape(P, nf * nt, ne)
    n_pos = zeros(Int64, nf, nt)
    n_neg = zeros(Int64, nf, nt)
    w = zeros(ne)
    a = zeros(nf * nt)
    @inbounds for _ = 1:nboot
        # number of times each trial is drawn
        fill!(w, 0.0)
        for _ = 1:ne
            w[rand(rng, 1:ne)] += 1.0
        end
        mul!(a, M, w)
        A = reshape(a, nf, nt)
        for f = 1:nf
            r = 0.0
            for j in bi
                r += A[f, j]
            end
            r /= length(bi)
            for j = 1:nt
                d = A[f, j] - r
                d > 0 && (n_pos[f, j] += 1)
                d < 0 && (n_neg[f, j] += 1)
            end
        end
    end
    # (the resamples with no change count for both sides)
    n_le = nboot .- n_pos
    n_ge = nboot .- n_neg
    return min.(1.0, 2 .* (min.(n_le, n_ge) .+ 1) ./ (nboot + 1))
end

# p-values corrected for multiple comparisons (`correction`: `:none` or a method of
# p_adjust()) over all points of a channel
function _erds_correct(p::AbstractArray, correction::Symbol)::Array{Float64}
    correction === :none && return Array{Float64}(p)
    return p_adjust(p; method = correction)
end

function _erds_check_boot(nboot::Int64, alpha::Real, correction::Symbol)::Nothing
    nboot >= 0 || throw(ArgumentError("nboot must be ≥ 0."))
    0 < alpha < 1 || throw(ArgumentError("alpha must be in (0, 1)."))
    _check_var(correction, [:none, :bonferroni, :holm, :fdr, :by, :bky], "correction")
    nboot > 0 && nboot < 1 / alpha &&
        _warn(
            "nboot = $nboot is too small for p < $alpha: use nboot ≥ $(ceil(Int64, 2 / alpha)).",
        )
    return nothing
end

"""
    erds(obj; <keyword arguments>)

Calculate event-related desynchronization/synchronization (ERD/ERS) time courses in a frequency band (Pfurtscheller & Aranibar 1979, Pfurtscheller & Lopes da Silva 1999), for each channel of an epoched NEURO object:

1. the epochs (trials) are band-pass filtered (zero-phase Butterworth filter)
2. with `itv = true` (inter-trial variance method, Kalcher & Pfurtscheller 1995), the mean of the filtered trials (the evoked, phase-locked activity) is subtracted from each trial
3. the power of each trial is the squared filtered signal (`method = :filter`) or the squared amplitude envelope (`method = :hilbert`, Hilbert transform)
4. the powers are averaged over the trials and smoothed with a moving average of `smooth` seconds
5. ERD/ERS = (A - R) / R × 100 [%], where A is the power at each time point and R the mean power of the reference (baseline) interval `bl`; negative values: ERD (power decrease), positive values: ERS (power increase)

Optionally the significance of the ERD/ERS at every time point is tested with a bootstrap of the trials (`nboot`; resamples of the trials with replacement, as Graimann et al. 2002): the p-value is two-sided, the proportion of resamples in which the ERD/ERS does not differ from 0 in the observed direction (on the same resample of trials as its baseline).

For averaged objects, epoch 1 (the average) is not used.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (epoched, the epochs time-locked to the events)
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `flim::Tuple{Real, Real}`: frequency band in Hz, e.g. `(8, 12)`
- `bl::Tuple{Real, Real}`: reference (baseline) interval in seconds (epoch time), e.g. `(-1.0, 0.0)`
- `method::Symbol=:filter`: power of the trials:
    - `:filter`: squared band-pass filtered signal (classical method)
    - `:hilbert`: squared amplitude envelope of the band-pass filtered signal
- `itv::Bool=false`: if `true`, use the inter-trial variance (the evoked activity is subtracted from each trial: induced ERD/ERS only)
- `order::Int64=4`: order of the Butterworth band-pass filter
- `smooth::Real=0.125`: length of the moving average in seconds; `0`: no smoothing
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time points to return and test in seconds (e.g. the baseline and the interval of interest, without the edges of the epoch); the power is calculated over the whole epoch; `nothing`: all time points
- `nboot::Int64=0`: number of bootstrap resamples of the trials; `0`: no test; the smallest p-value is `2 / (nboot + 1)`, so with a correction for many points use many resamples (e.g. ≥ 1000)
- `alpha::Real=0.05`: significance level (`mask`)
- `correction::Symbol=:fdr`: correction of the p-values of each channel for multiple comparisons (over its time points): `:none`, `:bonferroni`, `:holm`, `:fdr` (Benjamini-Hochberg), `:by` (Benjamini-Yekutieli), `:bky` (two-stage Benjamini-Krieger-Yekutieli)
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap (e.g. `Random.Xoshiro(1)` for reproducible results)
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)

# Returns

`NeuroAnalyzer.TIMECOURSE`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `erds::Matrix{Float64}`: ERD/ERS in %, shape (channels, time points)
- `p::Matrix{Float64}`: band power averaged over the trials (smoothed), shape (channels, time points)
- `r::Vector{Float64}`: mean power of the baseline of each channel
- `t::Vector{Float64}`: time points in seconds
- `pv::Union{Nothing, Matrix{Float64}}`: p-values of the bootstrap test (corrected with `correction`), shape (channels, time points); `nothing` if `nboot = 0`
- `mask::Union{Nothing, BitMatrix}`: significant time points (`pv < alpha`); `nothing` if `nboot = 0`

# Notes

The band-pass filter is applied to each epoch, mirrored at both ends (the filter transients fall into the mirrored parts); still, the first and last few cycles of the band are less reliable, so the epochs should extend beyond the baseline and the interval of interest. The bootstrap test covers the time points in `tlim` (by default all of them, including the edges of the epoch): with `correction = :fdr`, power changes at the edges would lower the threshold of the other points, so restrict `tlim` to the baseline and the interval of interest. The baseline should end before the event (with a margin of half the smoothing window). With `itv = true`, the evoked activity of all trials is subtracted in each bootstrap resample.

# See also

`plot(timecourse)`, `erds_tf()`, `plot_erds()`, `plot_erds_topo()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 1, ep_len = 3)
r = erds(e; ch = "C3", flim = (8, 13), bl = (-1, 0))
plot(r)
```

# References

1. Pfurtscheller G, Aranibar A. Evaluation of event-related desynchronization (ERD) preceding and following voluntary self-paced movement. Electroencephalogr Clin Neurophysiol. 1979;46(2):138–146.
2. Kalcher J, Pfurtscheller G. Discrimination between phase-locked and non-phase-locked event-related EEG activity. Electroencephalogr Clin Neurophysiol. 1995;94(5):381–384.
3. Pfurtscheller G, Lopes da Silva FH. Event-related EEG/MEG synchronization and desynchronization: basic principles. Clin Neurophysiol. 1999;110(11):1842–1857.
4. Graimann B, Huggins JE, Levine SP, Pfurtscheller G. Visualization of significant ERD/ERS patterns in multichannel EEG and ECoG data. Clin Neurophysiol. 2002;113(1):43–47.
"""
function erds(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    flim::Tuple{Real, Real},
    bl::Tuple{Real, Real},
    method::Symbol = :filter,
    itv::Bool = false,
    order::Int64 = 4,
    smooth::Real = 0.125,
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    nboot::Int64 = 0,
    alpha::Real = 0.05,
    correction::Symbol = :fdr,
    rng::AbstractRNG = Random.default_rng(),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
)::NA.TIMECOURSE
    # validate
    _check_var(method, [:filter, :hilbert], "method")
    nepochs(obj) > 1 || throw(ArgumentError("ERD/ERS requires an epoched object."))
    fs = sr(obj)
    0 < flim[1] < flim[2] ||
        throw(ArgumentError("flim must be (f1, f2) with 0 < f1 < f2 Hz."))
    flim[2] < fs / 2 || throw(ArgumentError("flim must be < $(fs / 2) Hz (Nyquist)."))
    order >= 1 || throw(ArgumentError("order must be ≥ 1."))
    smooth >= 0 || throw(ArgumentError("smooth must be ≥ 0."))
    _erds_check_boot(nboot, alpha, correction)

    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ep = _erds_epochs(obj)
    t = Vector{Float64}(obj.epoch_time)
    bi = _erds_bl(bl, t)
    ti = _erds_tlim(tlim, t)

    ch_n = length(ch)
    ep_n = length(ep)
    nt = length(t)
    ns = max(1, round(Int64, smooth * fs))

    flt = filter_create(;
        fprototype = :butterworth,
        ftype = :bp,
        cutoff = flim,
        fs = fs,
        order = order,
    )

    # independent random numbers of the channels (reproducible with a seeded rng)
    seeds = rand(rng, UInt64, ch_n)

    e = zeros(ch_n, nt)
    p = zeros(ch_n, nt)
    r = zeros(ch_n)
    pv = nboot > 0 ? zeros(ch_n, length(ti)) : nothing

    @inbounds Threads.@threads for ch_idx = 1:ch_n
        # band-pass filtered trials (time × trial); each trial is mirrored at both ends
        # (the edge transients of the filter and of the Hilbert transform fall into the
        # mirrored parts, which are removed after the power is calculated)
        # (trials are filtered in blocks to keep the memory use low)
        P = zeros(nt, ep_n)
        x = itv ? zeros(3 * nt, ep_n) : zeros(0, 0)
        x_bl = zeros(3 * nt, min(ep_n, 16))
        for k1 = 1:size(x_bl, 2):ep_n
            ks = k1:min(k1 + size(x_bl, 2) - 1, ep_n)
            for (i, k) in enumerate(ks), idx = 1:nt
                v = obj.data[ch[ch_idx], idx, ep[k]]
                x_bl[nt + 1 - idx, i] = v
                x_bl[nt + idx, i] = v
                x_bl[3 * nt + 1 - idx, i] = v
            end
            y = filtfilt(flt, length(ks) == size(x_bl, 2) ? x_bl : x_bl[:, eachindex(ks)])
            if itv
                x[:, ks] = y
            else
                _erds_power!(@view(P[:, ks]), y, method)
            end
        end
        if itv
            # inter-trial variance: the evoked activity is removed (before the envelope)
            x .-= mean(x; dims = 2)
            _erds_power!(P, x, method)
            # N / (N - 1): the mean over the trials is the unbiased variance
            P .*= ep_n / (ep_n - 1)
        end
        # smoothing (linear: the same before and after averaging over the trials)
        if ns > 1
            for k = 1:ep_n
                P[:, k] = _erds_smooth(@view(P[:, k]), ns)
            end
        end
        A = vec(mean(P; dims = 2))
        p[ch_idx, :] = A
        r[ch_idx] = mean(@view(A[bi]))
        e[ch_idx, :] = _erds_pct(reshape(A, 1, nt), bi)
        if nboot > 0
            pb = _erds_boot(reshape(P, 1, nt, ep_n), bi; nboot = nboot,
                rng = Random.Xoshiro(seeds[ch_idx]))
            pv[ch_idx, :] = _erds_correct(vec(pb)[ti], correction)
        end
    end

    mask = isnothing(pv) ? nothing : pv .< alpha

    return _result(
        NA.TIMECOURSE, :erds, obj, ch,
        (; erds = e[:, ti], p = p[:, ti], r, t = t[ti], pv, mask);
        bl, flim,
    )
end

"""
    erds_tf(obj; <keyword arguments>)

Calculate event-related desynchronization/synchronization (ERD/ERS) time-frequency maps for each channel of an epoched NEURO object: the time-frequency power of the trials (`spectrogram()`, default: Morlet wavelets) is averaged over the trials and expressed as the change (in %) from the mean power of the reference (baseline) interval `bl` at each frequency: ERD/ERS = (A - R) / R × 100. Negative values: ERD (power decrease), positive values: ERS (power increase).

With `itv = true` (inter-trial variance method), the mean of the trials (the evoked activity) is subtracted from each trial before the time-frequency transform: induced ERD/ERS only.

Optionally the significance of the ERD/ERS at every time-frequency point is tested with a bootstrap of the trials (`nboot`; Graimann et al. 2002), see `erds()`.

For averaged objects, epoch 1 (the average) is not used.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (epoched, the epochs time-locked to the events)
- `ch::Union{String, Vector{String}, Regex}`: channel name(s)
- `bl::Tuple{Real, Real}`: reference (baseline) interval in seconds (epoch time), e.g. `(-1.0, 0.0)`
- `flim::Union{Nothing, Tuple{Real, Real}}=nothing`: frequencies to keep in Hz; `nothing`: all frequencies above 0 Hz
- `itv::Bool=false`: if `true`, use the inter-trial variance (the evoked activity is subtracted from each trial)
- `method::Symbol=:mw`: time-frequency method of `spectrogram()` (`:stft`, `:mt`, `:mw`, `:gh`, `:cwt`)
- `ncyc::Union{Int64, Tuple{Int64, Int64}}=(3, 10)`: number of cycles of the Morlet wavelets (`:mw`), see `spectrogram()`
- `tlim::Union{Nothing, Tuple{Real, Real}}=nothing`: time points to return and test in seconds (e.g. the baseline and the interval of interest, without the edges of the epoch); the power is calculated over the whole epoch; `nothing`: all time points
- `nboot::Int64=0`: number of bootstrap resamples of the trials; `0`: no test; the smallest p-value is `2 / (nboot + 1)`, so with a correction for many points use many resamples (e.g. ≥ 1000)
- `alpha::Real=0.05`: significance level (`mask`)
- `correction::Symbol=:fdr`: correction of the p-values of each channel for multiple comparisons (over its time-frequency points): `:none`, `:bonferroni`, `:holm`, `:fdr` (Benjamini-Hochberg), `:by` (Benjamini-Yekutieli), `:bky` (two-stage Benjamini-Krieger-Yekutieli)
- `rng::AbstractRNG=Random.default_rng()`: random number generator of the bootstrap
- `exclude_bad_channels::Bool=NeuroAnalyzer.exclude_bad_channels`: if `true`, channels marked as bad are not used (default: the `exclude_bad_channels` preference, see `set_prefs()`)
- `kwargs...`: other arguments of `spectrogram()`, e.g. `wlen`, `woverlap` (`:stft`, `:mt`), `gw` (`:gh`), `wt` (`:cwt`)

# Returns

`NeuroAnalyzer.SPECTROGRAM`: the values (used as a named tuple) with the channels, their locations and units, plotted with `plot()`:

- `erds::Array{Float64, 3}`: ERD/ERS in %, shape (frequencies, time points, channels)
- `f::Vector{Float64}`: frequencies in Hz
- `t::Vector{Float64}`: time points in seconds
- `pv::Union{Nothing, Array{Float64, 3}}`: p-values of the bootstrap test (corrected with `correction`), shape (frequencies, time points, channels); `nothing` if `nboot = 0`
- `mask::Union{Nothing, BitArray{3}}`: significant points (`pv < alpha`); `nothing` if `nboot = 0`

# Notes

The time resolution of the map depends on the method: the wavelets of low frequencies (and the windows of `:stft` and `:mt`) are long, so the edges of the epoch and the power near the baseline limits are smeared; the epochs should extend beyond the baseline and the interval of interest, and `tlim` should exclude the edges (the test with `correction = :fdr` would otherwise include them). For `:stft` and `:mt` the time points are the centers of the windows.

# See also

`plot(spectrogram)`, `erds()`, `plot_erds()`, `plot_erds_topo()`

# Examples

```julia
e = epoch(eeg; marker_value = "s70", offset = 1, ep_len = 3)
r = erds_tf(e; ch = "C3", bl = (-1, 0), flim = (4, 40))
plot(r)
```

# References

1. Pfurtscheller G, Lopes da Silva FH. Event-related EEG/MEG synchronization and desynchronization: basic principles. Clin Neurophysiol. 1999;110(11):1842–1857.
2. Graimann B, Huggins JE, Levine SP, Pfurtscheller G. Visualization of significant ERD/ERS patterns in multichannel EEG and ECoG data. Clin Neurophysiol. 2002;113(1):43–47.
"""
function erds_tf(
    obj::NA.NEURO;
    ch::Union{String, Vector{String}, Regex},
    bl::Tuple{Real, Real},
    flim::Union{Nothing, Tuple{Real, Real}} = nothing,
    itv::Bool = false,
    method::Symbol = :mw,
    ncyc::Union{Int64, Tuple{Int64, Int64}} = (3, 10),
    tlim::Union{Nothing, Tuple{Real, Real}} = nothing,
    nboot::Int64 = 0,
    alpha::Real = 0.05,
    correction::Symbol = :fdr,
    rng::AbstractRNG = Random.default_rng(),
    exclude_bad_channels::Bool = _exclude_bad_channels(),
    kwargs...,
)::NA.SPECTROGRAM
    # validate
    _check_var(method, [:stft, :mt, :mw, :gh, :cwt], "method")
    nepochs(obj) > 1 || throw(ArgumentError("ERD/ERS requires an epoched object."))
    haskey(kwargs, :db) && throw(ArgumentError("db is not used: ERD/ERS is in %."))
    _erds_check_boot(nboot, alpha, correction)

    ch = _get_ch(obj, ch, exclude_bad_channels)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    ep = _erds_epochs(obj)
    ch_n = length(ch)
    ep_n = length(ep)

    # trials of the channels (the evoked activity removed with itv)
    o = _silent(() -> keep_channel(obj; ch = labels(obj)[ch]))
    o = length(ep) == nepochs(o) ? o : _silent(() -> keep_epoch(o; ep = ep))
    itv && (o.data .-= mean(o.data; dims = 3))
    sp = _silent(
        () -> NA.spectrogram(
            o;
            ch = labels(o),
            db = false,
            method = method,
            ncyc = ncyc,
            exclude_bad_channels = false,
            kwargs...,
        ),
    )
    f = sp.f
    t = sp.t
    # frequencies
    if isnothing(flim)
        fi = findall(>(0), f)
    else
        _check_tuple(flim, (f[1], f[end]), "flim")
        fi = findall(x -> flim[1] <= x <= flim[2], f)
        fi = Base.filter(i -> f[i] > 0, fi)
    end
    isempty(fi) && throw(ArgumentError("No frequencies above 0 Hz in flim."))
    f = f[fi]
    bi = _erds_bl(bl, t)
    ti = _erds_tlim(tlim, t)

    # power of the trials (frequency, time, channel, trial)
    P = length(fi) == size(sp.p, 1) ? sp.p : sp.p[fi, :, :, :]
    itv && (P .*= ep_n / (ep_n - 1))

    seeds = rand(rng, UInt64, ch_n)
    e = zeros(length(f), length(ti), ch_n)
    pv = nboot > 0 ? zeros(length(f), length(ti), ch_n) : nothing
    @inbounds Threads.@threads for ch_idx = 1:ch_n
        A = dropdims(mean(@view(P[:, :, ch_idx, :]); dims = 3); dims = 3)
        e[:, :, ch_idx] = _erds_pct(A, bi)[:, ti]
        if nboot > 0
            Pc = P[:, :, ch_idx, :]
            pb = _erds_boot(Pc, bi; nboot = nboot, rng = Random.Xoshiro(seeds[ch_idx]))
            pv[:, :, ch_idx] = _erds_correct(pb[:, ti], correction)
        end
    end

    mask = isnothing(pv) ? nothing : pv .< alpha

    return _result(
        NA.SPECTROGRAM, :erds_tf, obj, ch, (; erds = e, f, t = t[ti], pv, mask);
        method, bl,
    )
end
