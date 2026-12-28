export artrem_cwd
export artrem_cwd!

"""
    _artrem_cwd(s, t; <keyword arguments>)

Remove an artifact from a signal using continuous wavelet decomposition (CWD).

The signal is transformed into the time-frequency domain via CWD; the coefficients within the specified time (`tseg`) and frequency (`fseg`) windows are reconstructed via the inverse CWD (iCWD) and subtracted from the signal. Because only the artifact is reconstructed, the rest of the signal is not affected by the (approximate) iCWD.

# Arguments

- `s::AbstractVector`: signal vector
- `t::AbstractVector`: time-point vector corresponding to `s`; must not be empty
- `fs::Int64`: sampling rate in Hz; must be ≥ 1
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet to use (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl for available wavelets
- `tseg::Tuple{Real, Real}`: time window of the artifact `(t_start, t_end)` in seconds; must be a strictly ascending pair within `[t[1], t[end]]`
- `fseg::Tuple{Real, Real}`: frequency window of the artifact `(f_low, f_high)` in Hz; must be a strictly ascending pair within the wavelet frequency range
- `type::Symbol=:pd`: inverse CWD reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `Vector{Float64}`: artifact-corrected signal of the same length as `s`
"""
function _artrem_cwd(
    s::AbstractVector,
    t::AbstractVector;
    fs::Int64,
    wt::T = wavelet(Morlet(2π); β = 1),
    tseg::Tuple{Real, Real},
    fseg::Tuple{Real, Real},
    type::Symbol = :pd,
)::Vector{Float64} where {T <: CWT}
    # validate
    fs >= 1 || throw(ArgumentError("fs must be ≥ 1."))

    # compute the wavelet frequency axis, then validate the segment bounds
    f = _cwtfrq(s; fs = fs, wt = wt)
    _check_tuple(tseg, (t[1], t[end]), "tseg")
    _check_tuple(fseg, (f[1], f[end]), "fseg")

    # forward CWD → complex coefficient matrix (frequencies × time); complex coefficients
    # are needed for an accurate reconstruction
    coef = NA._cwd(s; wt = wt, complex = true)

    # find the nearest frequency and time indices for the artifact window
    f_idx1 = vsearch(fseg[1], f)
    f_idx2 = vsearch(fseg[2], f)
    t_idx1 = vsearch(tseg[1], t)
    t_idx2 = vsearch(tseg[2], t)

    # keep only the artifact region of the coefficient matrix
    art = zero(coef)
    art[f_idx1:f_idx2, t_idx1:t_idx2] = @view(coef[f_idx1:f_idx2, t_idx1:t_idx2])

    # reconstruct the artifact via inverse CWD and subtract it (the iCWD is approximate:
    # reconstructing the whole signal would distort it also outside the artifact)
    return s .- vec(icwd(art; wt = wt, type = type))
end

"""
    artrem_cwd(obj; <keyword arguments>)

Remove an artifact from one channel and one epoch of a NEURO object using continuous wavelet decomposition (CWD).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `ch::String`: channel name; must resolve to exactly one channel
- `ep::Int64`: epoch index; must be a valid epoch number
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet to use (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl for available wavelets
- `tseg::Tuple{Real, Real}`: time window of the artifact `(t_start, t_end)` in seconds; must be a strictly ascending pair within `[t[1], t[end]]`
- `fseg::Tuple{Real, Real}`: frequency window of the artifact `(f_low, f_high)` in Hz; must be a strictly ascending pair within the wavelet frequency range
- `type::Symbol=:pd`: inverse CWD reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `NeuroAnalyzer.NEURO`: new object with the artifact removed from the specified channel and epoch

# See also

`denoise_cwd()`, `ica_remove()`, `plinterpolate_channel()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
# 1-5 Hz between 2 and 3 s of epoch 1
e = artrem_cwd(e; ch = "Fp1", ep = 1, tseg = (2, 3), fseg = (1, 5))
```
"""
function artrem_cwd(
    obj::NA.NEURO;
    ch::String,
    ep::Int64,
    wt::T = wavelet(Morlet(2π); β = 1),
    tseg::Tuple{Real, Real},
    fseg::Tuple{Real, Real},
    type::Symbol = :pd,
)::NA.NEURO where {T <: CWT}
    obj_new = deepcopy(obj)
    artrem_cwd!(obj_new; ch = ch, ep = ep, wt = wt, tseg = tseg, fseg = fseg, type = type)

    return obj_new
end

"""
    artrem_cwd!(obj; <keyword arguments>)

Remove an artifact from one channel and one epoch of a NEURO object in-place using continuous wavelet decomposition (CWD).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `ch::String`: channel name; must resolve to exactly one channel
- `ep::Int64`: epoch index; must be a valid epoch number
- `wt::T where {T <: CWT}=wavelet(Morlet(2π), β=1)`: wavelet to use (β = 1: more scales per octave than the `cwd()` default, for a more accurate reconstruction); see ContinuousWavelets.jl for available wavelets
- `tseg::Tuple{Real, Real}`: time window of the artifact `(t_start, t_end)` in seconds; must be a strictly ascending pair within `[t[1], t[end]]`
- `fseg::Tuple{Real, Real}`: frequency window of the artifact `(f_low, f_high)` in Hz; must be a strictly ascending pair within the wavelet frequency range
- `type::Symbol=:pd`: inverse CWD reconstruction method:
    - `:pd`: PenroseDelta (default; most accurate)
    - `:nd`: NaiveDelta
    - `:df`: DualFrames

# Returns

- `Nothing`

# See also

`denoise_cwd()`, `ica_remove()`, `plinterpolate_channel()`

# Examples

```julia
e = epoch(eeg; ep_len = 10)
# 1-5 Hz between 2 and 3 s of epoch 1
artrem_cwd!(e; ch = "Fp1", ep = 1, tseg = (2, 3), fseg = (1, 5))
```
"""
function artrem_cwd!(
    obj::NA.NEURO;
    ch::String,
    ep::Int64,
    wt::T = wavelet(Morlet(2π); β = 1),
    tseg::Tuple{Real, Real},
    fseg::Tuple{Real, Real},
    type::Symbol = :pd,
)::Nothing where {T <: CWT}
    # resolve channel names to integer indices
    ch = get_channel(obj; ch = ch)
    isempty(ch) && throw(ArgumentError("No channels selected."))
    length(ch) == 1 || throw(ArgumentError("ch must resolve to exactly one channel."))
    ch = ch[1]

    _check_epochs(obj, ep)

    obj.data[ch, :, ep] = _artrem_cwd(
        @view(obj.data[ch, :, ep]),
        obj.epoch_time;
        fs = sr(obj),
        wt = wt,
        tseg = tseg,
        fseg = fseg,
        type = type,
    )
    _history!(obj, "artrem_cwd", (; ch, ep, wt, tseg, fseg, type))

    return nothing
end
