export nibs_coil
export nibs_montage
export nibs_protocol

# a scalar or a vector of n values → vector of n values
function _nibs_vec(x, n::Int64, name::String)::Vector
    x isa AbstractVector || return fill(x, n)
    length(x) == n || throw(
        ArgumentError("$name must have $n values (one per element) or be a single value."),
    )
    return collect(x)
end

# coordinates (nothing: NaN, position from the label)
_nibs_xyz(x, n::Int64, name::String)::Vector{Float64} =
    isnothing(x) ? fill(NaN, n) : Float64.(_nibs_vec(x, n, name))

"""
    nibs_montage(; <keyword arguments>)

Create a montage of non-invasive brain stimulation: the electrodes of transcranial electrical stimulation (TES: tDCS, tACS, tRNS, tPCS) with their currents, or the coil positions of transcranial magnetic stimulation (TMS) with their intensities. The montage contains all a simulation of the field needs (e.g. SimNIBS); the waveform and the timing are parts of the protocol (`nibs_protocol()`).

Positions are labels of the EEG cap `cap` (e.g. `"F3"`) or coordinates in mm (`x`, `y`, `z`) in the coordinate frame `frame` (e.g. the space of the subject, `:ras`); coordinates take precedence over labels. `ydir` gives the orientation: the position (label) towards which the height (y) axis of a rectangular or elliptical electrode points, or the handle of a TMS coil (default: SimNIBS default orientation).

TES montages:

- `anode`, `cathode`: label(s) of the anode(s) and cathode(s); `current` (mA) is split equally among the anodes (positive) and among the cathodes (negative), each electrode is a separate channel, e.g. `nibs_montage(; anode = "F3", cathode = "Fp2", current = 2)` or a 4 × 1 high-definition montage `nibs_montage(; anode = "C3", cathode = ["FC1", "FC5", "CP1", "CP5"], current = 2, shape = :ellipse, width = 12, height = 12)`
- or `label` and `current` (mA, one value per electrode, positive: anodal; the currents of the channels sum to 0)

TMS montages: `type = :tms`, `label` (coil centres), `coil`, `distance`, `didt`, `intensity`.

The elements are stored in a DataFrame (`montage.elements`, one row per electrode or coil position): `:label`, `:x`, `:y`, `:z`, `:ydir`, `:ydir_x`, `:ydir_y`, `:ydir_z` (positions); TES: `:channel`, `:current` (mA), `:shape`, `:width`, `:height` (mm), `:thickness` (mm, 1–3 values: electrode and gel; gel and electrode; gel, electrode and sponge, as in SimNIBS); TMS: `:coil`, `:distance` (mm), `:didt` (A/µs), `:intensity` (% MSO).

# Arguments

- `type::Symbol=:tes`: `:tes` (electrodes) or `:tms` (coil positions)
- `anode::Union{Nothing, String, Vector{String}}=nothing`: anode label(s) (TES)
- `cathode::Union{Nothing, String, Vector{String}}=nothing`: cathode label(s) (TES)
- `label::Union{Nothing, String, Vector{String}}=nothing`: labels of the electrodes or coil positions (instead of `anode` and `cathode`)
- `current::Union{Nothing, Real, AbstractVector{<:Real}}=nothing`: current in mA: total current with `anode` and `cathode`, current of each electrode with `label` (TES; tACS: amplitude, tRNS: peak amplitude)
- `channel::Union{Nothing, Int64, Vector{Int64}}=nothing`: channel of each electrode (electrodes of one channel are connected and have the same current); `nothing`: one channel per electrode (TES)
- `x::Union{Nothing, Real, AbstractVector{<:Real}}=nothing`: x coordinates (mm); `nothing`: positions from the labels
- `y::Union{Nothing, Real, AbstractVector{<:Real}}=nothing`: y coordinates (mm)
- `z::Union{Nothing, Real, AbstractVector{<:Real}}=nothing`: z coordinates (mm)
- `ydir::Union{String, Vector{String}}=""`: label of the position the y axis of the electrode (or the coil handle) points to; `""`: default orientation
- `shape::Union{Symbol, Vector{Symbol}}=:rect`: electrode shape: `:rect`, `:ellipse` (circular: `width = height`) or `:custom` (TES)
- `width::Union{Real, AbstractVector{<:Real}}=50`: electrode width in mm (ellipse: diameter along x) (TES)
- `height::Union{Real, AbstractVector{<:Real}}=50`: electrode height in mm (ellipse: diameter along y) (TES)
- `thickness::Union{Real, AbstractVector{<:Real}}=4`: electrode thickness in mm, the same for all electrodes: 1 value (electrode and gel), 2 (gel, electrode) or 3 values (gel, electrode, sponge) (TES)
- `coil::Union{String, Vector{String}}=""`: coil model, e.g. SimNIBS coil file `"Magstim_70mm_Fig8.ccd"` (TMS)
- `distance::Union{Real, AbstractVector{<:Real}}=4`: distance between the coil and the scalp in mm (TMS)
- `didt::Union{Real, AbstractVector{<:Real}}=1`: rate of change of the coil current in A/µs (TMS)
- `intensity::Union{Real, AbstractVector{<:Real}}=NaN`: stimulator output in % of the maximum (% MSO), NaN: not given (TMS)
- `cap::String="EEG10-10_UI_Jurak_2007"`: EEG cap of the labels (SimNIBS default cap)
- `frame::Symbol=:unknown`: coordinate frame of the coordinates: `:ras` (space of the subject), `:mni`, `:head`, `:tkr`, `:unknown`
- `name::String=""`: name of the montage

# Returns

- `NeuroAnalyzer.NIBSMONTAGE`

# See also

`nibs_model()`, `nibs_protocol()`, `nibs_coil()`, `export_simnibs()`

# Examples

```julia
# tDCS, 2 mA, 5 × 7 cm pads
m = nibs_montage(; anode = "C3", cathode = "Fp2", current = 2, width = 50, height = 70)
# TMS, figure-of-eight coil over the left motor cortex
m = nibs_montage(; type = :tms, label = "C3", ydir = "Cz",
    coil = "Magstim_70mm_Fig8.ccd", intensity = 60)
```
"""
function nibs_montage(;
    type::Symbol = :tes,
    anode::Union{Nothing, String, Vector{String}} = nothing,
    cathode::Union{Nothing, String, Vector{String}} = nothing,
    label::Union{Nothing, String, Vector{String}} = nothing,
    current::Union{Nothing, Real, AbstractVector{<:Real}} = nothing,
    channel::Union{Nothing, Int64, Vector{Int64}} = nothing,
    x::Union{Nothing, Real, AbstractVector{<:Real}} = nothing,
    y::Union{Nothing, Real, AbstractVector{<:Real}} = nothing,
    z::Union{Nothing, Real, AbstractVector{<:Real}} = nothing,
    ydir::Union{String, Vector{String}} = "",
    shape::Union{Symbol, Vector{Symbol}} = :rect,
    width::Union{Real, AbstractVector{<:Real}} = 50,
    height::Union{Real, AbstractVector{<:Real}} = 50,
    thickness::Union{Real, AbstractVector{<:Real}} = 4,
    coil::Union{String, Vector{String}} = "",
    distance::Union{Real, AbstractVector{<:Real}} = 4,
    didt::Union{Real, AbstractVector{<:Real}} = 1,
    intensity::Union{Real, AbstractVector{<:Real}} = NaN,
    cap::String = "EEG10-10_UI_Jurak_2007",
    frame::Symbol = :unknown,
    name::String = "",
)::NA.NIBSMONTAGE
    # validate
    _check_var(type, [:tes, :tms], "type")
    if !isnothing(anode) || !isnothing(cathode)
        type === :tes || throw(ArgumentError("anode and cathode are TES parameters."))
        !isnothing(anode) && !isnothing(cathode) ||
            throw(ArgumentError("Both anode and cathode must be given."))
        isnothing(label) || throw(ArgumentError("Use either anode and cathode or label."))
        current isa Real || throw(
            ArgumentError(
                "With anode and cathode, current must be the total current (mA).",
            ),
        )
        current > 0 || throw(ArgumentError("current must be > 0 mA."))
        an = anode isa String ? [anode] : anode
        ca = cathode isa String ? [cathode] : cathode
        label = [an; ca]
        current = [
            fill(current / length(an), length(an));
            fill(-current / length(ca), length(ca))
        ]
    end
    isnothing(label) && throw(ArgumentError("label (or anode and cathode) must be given."))
    lbl = label isa String ? [label] : label
    n = length(lbl)

    df = DataFrame(
        :label => lbl,
        :x => _nibs_xyz(x, n, "x"),
        :y => _nibs_xyz(y, n, "y"),
        :z => _nibs_xyz(z, n, "z"),
        :ydir => String.(_nibs_vec(ydir, n, "ydir")),
        :ydir_x => fill(NaN, n),
        :ydir_y => fill(NaN, n),
        :ydir_z => fill(NaN, n),
    )
    if type === :tes
        isnothing(current) && throw(ArgumentError("current must be given (mA)."))
        df.channel =
            isnothing(channel) ? collect(1:n) : Int64.(_nibs_vec(channel, n, "channel"))
        df.current = Float64.(_nibs_vec(current, n, "current"))
        df.shape = Symbol.(_nibs_vec(shape, n, "shape"))
        df.width = Float64.(_nibs_vec(width, n, "width"))
        df.height = Float64.(_nibs_vec(height, n, "height"))
        th = Float64.(thickness isa Real ? [thickness] : collect(thickness))
        1 <= length(th) <= 3 || throw(ArgumentError("thickness must have 1–3 values (mm)."))
        df.thickness = [copy(th) for _ = 1:n]
    else
        isnothing(current) ||
            throw(ArgumentError("current is a TES parameter, use didt or intensity."))
        df.coil = String.(_nibs_vec(coil, n, "coil"))
        df.distance = Float64.(_nibs_vec(distance, n, "distance"))
        df.didt = Float64.(_nibs_vec(didt, n, "didt"))
        df.intensity = Float64.(_nibs_vec(intensity, n, "intensity"))
    end

    return NA.NIBSMONTAGE(type, df, cap, frame, Dict{Symbol, Any}(:name => name))
end

"""
    nibs_protocol(; <keyword arguments>)

Create a protocol of non-invasive brain stimulation: the montage (`nibs_montage()`), the waveform (TES) or the pulse sequence (TMS), the duration and the number of sessions.

Waveform parameters (`protocol.waveform`) of the stimulation types; parameters of other types are not accepted:

- `:tDCS`: none (the currents of the montage)
- `:tACS`: `frequency` (Hz, required), `phase` (degrees, default 0), `offset` (DC offset, mA, default 0); the currents of the montage are the amplitudes
- `:tRNS`: `band` (frequency band of the noise, Hz, default (100, 640): high-frequency tRNS), `offset` (mA, default 0); the currents of the montage are the peak amplitudes
- `:tPCS`: `pw` (pulse width, ms, required), `isi` (interval between pulse onsets, ms, required, > `pw`), `polarity` (`:mono` or `:bi`, default `:mono`)
- `:TMS`: single or paired pulses: `pulses` (number, default 1), `isi` (interval between pulses or pairs, s, required for `pulses` > 1), `ipi` (interval within a pair, ms; `nothing`: single pulses), `pulse` (`:biphasic` or `:monophasic`, default `:biphasic`)
- `:rTMS`: `frequency` (Hz, required), `pulses` (per train, required), `trains` (default 1), `iti` (interval between trains, s, default 0), `pulse`
- `:iTBS`, `:cTBS`: theta burst stimulation (Huang et al. 2005): bursts of 3 pulses at 50 Hz repeated at 5 Hz; `pulses` (default 600); iTBS: trains of 2 s every 10 s (`iti` = 8 s), cTBS: continuous; `pulse`

All TMS types: motor threshold `mt` (% MSO), its type `mt_type` (`:rmt`: resting, default; `:amt`: active) and the stimulation intensity relative to it, `mt_intensity` (% MT, e.g. 120); with both, the stimulator output `intensity` = `mt` × `mt_intensity` / 100 (% MSO, ≤ 100) is stored in the waveform and must agree with the intensities of the montage (if given).

The duration is given for TES (including the ramps) and computed from the pulse sequence for TMS. Sham TES: the ramps only (`sham = true`); sham TMS: sham coil.

# Arguments

- `type::Symbol`: stimulation type: `:tDCS`, `:tACS`, `:tRNS`, `:tPCS`, `:TMS`, `:rTMS`, `:iTBS`, `:cTBS`
- `montage::NeuroAnalyzer.NIBSMONTAGE`: electrodes (TES) or coil positions (TMS)
- `duration::Union{Nothing, Real}=nothing`: duration of a session in s (TES, required)
- `ramp_in::Real=0`: ramp-in duration in s (TES)
- `ramp_out::Real=0`: ramp-out duration in s (TES)
- `sham::Bool=false`: sham stimulation
- `sessions::Int64=1`: number of sessions
- `frequency::Union{Nothing, Real}=nothing`: frequency in Hz (tACS, rTMS)
- `phase::Union{Nothing, Real}=nothing`: phase in degrees (tACS)
- `offset::Union{Nothing, Real}=nothing`: DC offset in mA (tACS, tRNS)
- `band::Union{Nothing, Tuple{Real, Real}}=nothing`: noise band in Hz (tRNS)
- `pw::Union{Nothing, Real}=nothing`: pulse width in ms (tPCS)
- `isi::Union{Nothing, Real}=nothing`: interval between pulse onsets: ms (tPCS), s (TMS)
- `polarity::Union{Nothing, Symbol}=nothing`: `:mono` or `:bi` (tPCS)
- `pulses::Union{Nothing, Int64}=nothing`: number of pulses (TMS; rTMS: per train)
- `ipi::Union{Nothing, Real}=nothing`: interval within a pulse pair in ms (TMS)
- `trains::Union{Nothing, Int64}=nothing`: number of trains (rTMS)
- `iti::Union{Nothing, Real}=nothing`: interval between trains in s (rTMS, iTBS)
- `pulse::Union{Nothing, Symbol}=nothing`: pulse shape: `:biphasic` or `:monophasic` (TMS)
- `mt::Union{Nothing, Real}=nothing`: motor threshold of the subject in % MSO (TMS)
- `mt_type::Union{Nothing, Symbol}=nothing`: `:rmt` (resting motor threshold, default) or `:amt` (active motor threshold) (TMS)
- `mt_intensity::Union{Nothing, Real}=nothing`: stimulation intensity in % of the motor threshold, e.g. 120 (TMS)
- `name::String=""`: name of the protocol

# Returns

- `NeuroAnalyzer.NIBSPROTOCOL`

# See also

`nibs_model()`, `nibs_montage()`, `nibs_coil()`, `tdcs_dose()`, `tacs_dose()`, `tpcs_dose()`, `run_simnibs()`

# Examples

```julia
m = nibs_montage(; anode = "C3", cathode = "Fp2", current = 2)
p = nibs_protocol(; type = :tDCS, montage = m, duration = 1200, ramp_in = 30,
    ramp_out = 30)
tdcs_dose(p)
```
"""
function nibs_protocol(;
    type::Symbol,
    montage::NA.NIBSMONTAGE,
    duration::Union{Nothing, Real} = nothing,
    ramp_in::Real = 0,
    ramp_out::Real = 0,
    sham::Bool = false,
    sessions::Int64 = 1,
    frequency::Union{Nothing, Real} = nothing,
    phase::Union{Nothing, Real} = nothing,
    offset::Union{Nothing, Real} = nothing,
    band::Union{Nothing, Tuple{Real, Real}} = nothing,
    pw::Union{Nothing, Real} = nothing,
    isi::Union{Nothing, Real} = nothing,
    polarity::Union{Nothing, Symbol} = nothing,
    pulses::Union{Nothing, Int64} = nothing,
    ipi::Union{Nothing, Real} = nothing,
    trains::Union{Nothing, Int64} = nothing,
    iti::Union{Nothing, Real} = nothing,
    pulse::Union{Nothing, Symbol} = nothing,
    mt::Union{Nothing, Real} = nothing,
    mt_type::Union{Nothing, Symbol} = nothing,
    mt_intensity::Union{Nothing, Real} = nothing,
    name::String = "",
)::NA.NIBSPROTOCOL
    # validate
    _check_var(type, [_NIBS_TES_TYPES..., _NIBS_TMS_TYPES...], "type")
    tes = type in _NIBS_TES_TYPES
    # waveform parameters accepted by each type
    given = Dict{Symbol, Any}(
        k => v for (k, v) in (
            :frequency => frequency, :phase => phase, :offset => offset, :band => band,
            :pw => pw, :isi => isi, :polarity => polarity, :pulses => pulses,
            :ipi => ipi,
            :trains => trains, :iti => iti, :pulse => pulse, :mt => mt,
            :mt_type => mt_type,
            :mt_intensity => mt_intensity,
        ) if !isnothing(v)
    )
    accepted = Dict(
        :tDCS => Symbol[],
        :tACS => [:frequency, :phase, :offset],
        :tRNS => [:band, :offset],
        :tPCS => [:pw, :isi, :polarity],
        :TMS => [:pulses, :isi, :ipi, :pulse],
        :rTMS => [:frequency, :pulses, :trains, :iti, :pulse],
        :iTBS => [:pulses, :iti, :pulse],
        :cTBS => [:pulses, :pulse],
    )[type]
    # motor threshold: all TMS types
    tes || append!(accepted, [:mt, :mt_type, :mt_intensity])
    wrong = setdiff(collect(keys(given)), accepted)
    isempty(wrong) || throw(
        ArgumentError(
            "$(join(string.(sort(wrong)), ", ")) $(length(wrong) == 1 ? "is not a parameter" : "are not parameters") of $type.",
        ),
    )
    get(given, :pulse, :biphasic) in (:biphasic, :monophasic) ||
        throw(ArgumentError("pulse must be :biphasic or :monophasic."))

    w = Dict{Symbol, Any}()
    if type === :tACS
        haskey(given, :frequency) ||
            throw(ArgumentError("frequency must be given for tACS."))
        frequency > 0 || throw(ArgumentError("frequency must be > 0 Hz."))
        w[:frequency] = Float64(frequency)
        w[:phase] = Float64(something(phase, 0))
        w[:offset] = Float64(something(offset, 0))
    elseif type === :tRNS
        b = Float64.(something(band, (100, 640)))
        0 <= b[1] < b[2] ||
            throw(ArgumentError("band must be (low, high) Hz with 0 ≤ low < high."))
        w[:band] = (b[1], b[2])
        w[:offset] = Float64(something(offset, 0))
    elseif type === :tPCS
        !isnothing(pw) && !isnothing(isi) ||
            throw(ArgumentError("pw and isi must be given for tPCS."))
        pw > 0 || throw(ArgumentError("pw must be > 0 ms."))
        isi > pw || throw(ArgumentError("isi must be > pw."))
        _check_var(something(polarity, :mono), [:mono, :bi], "polarity")
        w[:pw] = Float64(pw)
        w[:isi] = Float64(isi)
        w[:polarity] = something(polarity, :mono)
    elseif type === :TMS
        n = something(pulses, 1)
        n >= 1 || throw(ArgumentError("pulses must be ≥ 1."))
        n > 1 && isnothing(isi) && throw(ArgumentError("isi must be given for pulses > 1."))
        isnothing(isi) || isi > 0 || throw(ArgumentError("isi must be > 0 s."))
        isnothing(ipi) || ipi > 0 || throw(ArgumentError("ipi must be > 0 ms."))
        w[:pulses] = n
        w[:isi] = isnothing(isi) ? nothing : Float64(isi)
        w[:ipi] = isnothing(ipi) ? nothing : Float64(ipi)
        w[:pulse] = something(pulse, :biphasic)
    elseif type === :rTMS
        !isnothing(frequency) && !isnothing(pulses) ||
            throw(ArgumentError("frequency and pulses (per train) must be given for rTMS."))
        frequency > 0 || throw(ArgumentError("frequency must be > 0 Hz."))
        pulses >= 1 || throw(ArgumentError("pulses must be ≥ 1."))
        something(trains, 1) >= 1 || throw(ArgumentError("trains must be ≥ 1."))
        something(iti, 0) >= 0 || throw(ArgumentError("iti must be ≥ 0 s."))
        w[:frequency] = Float64(frequency)
        w[:pulses] = pulses
        w[:trains] = something(trains, 1)
        w[:iti] = Float64(something(iti, 0))
        w[:pulse] = something(pulse, :biphasic)
    elseif type in (:iTBS, :cTBS)
        n = something(pulses, 600)
        n >= 3 && n % 3 == 0 ||
            throw(ArgumentError("pulses must be a multiple of 3 (bursts of 3 pulses)."))
        w[:pulses] = n
        w[:burst_pulses] = 3
        w[:burst_frequency] = 50.0
        w[:frequency] = 5.0
        if type === :iTBS
            something(iti, 8) >= 0 || throw(ArgumentError("iti must be ≥ 0 s."))
            w[:train] = 2.0
            w[:iti] = Float64(something(iti, 8))
        end
        w[:pulse] = something(pulse, :biphasic)
    end

    # motor threshold (% MSO) and the intensity relative to it (% MT) → stimulator output (% MSO)
    if !tes
        isnothing(mt) || 0 < mt <= 100 ||
            throw(ArgumentError("mt must be in (0, 100] % MSO."))
        _check_var(something(mt_type, :rmt), [:rmt, :amt], "mt_type")
        isnothing(mt_intensity) || mt_intensity > 0 ||
            throw(ArgumentError("mt_intensity must be > 0 % MT."))
        w[:mt] = isnothing(mt) ? nothing : Float64(mt)
        w[:mt_type] = something(mt_type, :rmt)
        w[:mt_intensity] = isnothing(mt_intensity) ? nothing : Float64(mt_intensity)
        w[:intensity] = nothing
        if !isnothing(mt) && !isnothing(mt_intensity)
            i = mt * mt_intensity / 100
            i <= 100 || throw(
                ArgumentError(
                    "mt × mt_intensity = $(round(i; digits = 1)) % MSO exceeds 100 % MSO.",
                ),
            )
            # the intensities of the montage (if given) must agree
            for (l, im) in zip(montage.elements.label, montage.elements.intensity)
                isnan(im) || abs(im - i) <= 0.5 ||
                    throw(
                        ArgumentError(
                            "Intensity of $l in the montage ($im % MSO) differs from mt × mt_intensity ($(round(i; digits = 1)) % MSO).",
                        ),
                    )
            end
            w[:intensity] = i
        end
    end

    # duration: given (TES) or from the pulse sequence (TMS)
    if tes
        isnothing(duration) && throw(ArgumentError("duration must be given for $type (s)."))
        d = Float64(duration)
    else
        isnothing(duration) ||
            throw(ArgumentError("duration of $type is computed from the pulse sequence."))
        ramp_in == 0 && ramp_out == 0 ||
            throw(ArgumentError("ramp_in and ramp_out are TES parameters."))
        d = if type === :TMS
            isnothing(w[:isi]) ? 0.0 : (w[:pulses] - 1) * w[:isi]
        elseif type === :rTMS
            w[:trains] * w[:pulses] / w[:frequency] + (w[:trains] - 1) * w[:iti]
        else
            # bursts at 5 Hz: the last burst lasts 2 inter-pulse intervals (40 ms)
            nb = w[:pulses] ÷ 3
            if type === :cTBS
                (nb - 1) / w[:frequency] + 2 / w[:burst_frequency]
            else
                bpt = round(Int64, w[:train] * w[:frequency])
                nt = cld(nb, bpt)
                (nt - 1) * (w[:train] + w[:iti]) +
                (nb - (nt - 1) * bpt - 1) / w[:frequency] +
                2 / w[:burst_frequency]
            end
        end
    end

    return NA.NIBSPROTOCOL(
        type, montage, w, d, Float64(ramp_in), Float64(ramp_out), sham, sessions,
        Dict{Symbol, Any}(:name => name),
    )
end

"""
    _coil_fig8(; r_in, r_out, turns, step)

Figure-8 TMS coil as magnetic dipoles: two flat wings side by side (centers at x = ±`r_out`, touching at the origin) with the currents in opposite directions, each wing `turns` circular windings with radii from `r_in` to `r_out`, in the plane z = 0. A current loop is equivalent to magnetic dipoles spread over its area (moment per area: current × normal), so the windings of a wing are dipoles on a polar grid over the wing (cells of about `step`, edges at the radii of the windings) with the moment of a cell: its area × the number of windings enclosing it.

# Arguments

- `r_in::Real`: radius of the innermost winding in m
- `r_out::Real`: radius of the outermost winding in m
- `turns::Int64`: number of windings of a wing
- `step::Real`: size of the grid cells in m

# Returns

Named tuple:

- `pos::Matrix{Float64}`: dipole positions in m (coil frame), dipoles × 3
- `mom::Matrix{Float64}`: dipole moments per ampere of the coil current in A·m²/A (z component; positive in the wing at x = −`r_out`), dipoles × 3
"""
function _coil_fig8(;
    r_in::Real,
    r_out::Real,
    turns::Int64,
    step::Real,
)::@NamedTuple{pos::Matrix{Float64}, mom::Matrix{Float64}}
    rw = turns == 1 ? [Float64(r_out)] : collect(range(r_in, r_out; length = turns))
    # ring edges: a regular grid and the radii of the windings
    edges = sort(unique(round.([collect(0:step:r_out); rw]; digits = 12)))
    pos = Vector{Float64}[]
    mom = Vector{Float64}[]
    for (cx, sgn) in ((-r_out, 1.0), (r_out, -1.0))
        for i = 1:(length(edges) - 1)
            s1, s2 = edges[i], edges[i + 1]
            sm = (s1 + s2) / 2
            # windings enclosing the ring
            nw = count(>(sm), rw)
            nw == 0 && continue
            nθ = max(6, ceil(Int64, 2π * sm / step))
            area = π * (s2^2 - s1^2) / nθ
            for k = 1:nθ
                θ = 2π * (k - 0.5) / nθ
                push!(pos, [cx + sm * cos(θ), sm * sin(θ), 0.0])
                push!(mom, [0.0, 0.0, sgn * nw * area])
            end
        end
    end
    return (pos = permutedims(reduce(hcat, pos)), mom = permutedims(reduce(hcat, mom)))
end

"""
    nibs_coil(type; <keyword arguments>)

Create a TMS coil (`NeuroAnalyzer.NIBSCOIL`) of a built-in geometry, as magnetic dipoles in the coil frame (origin: center of the windings, z axis away from the head, y axis along the handle), e.g. for `nibs_model()`.

Coils:

- `:fig8`: figure-8 coil: two flat round wings side by side along the x axis (touching at the center of the coil), the currents of the wings in opposite directions; each wing `turns` windings with radii from `r_in` to `r_out`; default: about a 70 mm figure-8 coil (winding diameters 56–87 mm, 9 turns per wing). With a positive dI/dt the field under the center of the coil points away from the handle (−y; e.g. the handle pointing backwards: posterior-anterior field)

# Arguments

- `type::Symbol=:fig8`: coil geometry
- `r_in::Real=28`: radius of the innermost winding of a wing in mm (`:fig8`)
- `r_out::Real=43.5`: radius of the outermost winding of a wing in mm (`:fig8`)
- `turns::Int64=9`: number of windings of a wing (`:fig8`)
- `step::Real=1.5`: spacing of the dipoles in mm
- `didt_max::Real=NaN`: dI/dt at 100% of the stimulator output (A/µs), for intensities in % MSO; NaN: unknown
- `name::String=""`: name of the coil; `""`: from the geometry

# Returns

- `NeuroAnalyzer.NIBSCOIL`

# See also

`nibs_model()`, `nibs_montage()`, `nibs_protocol()`
"""
function nibs_coil(
    type::Symbol = :fig8;
    r_in::Real = 28,
    r_out::Real = 43.5,
    turns::Int64 = 9,
    step::Real = 1.5,
    didt_max::Real = NaN,
    name::String = "",
)::NA.NIBSCOIL
    # validate
    _check_var(type, [:fig8], "type")
    0 < r_in <= r_out || throw(ArgumentError("r_in must be > 0 and ≤ r_out."))
    turns >= 1 || throw(ArgumentError("turns must be ≥ 1."))
    0 < step <= r_out || throw(ArgumentError("step must be > 0 and ≤ r_out."))
    c = _coil_fig8(;
        r_in = r_in / 1000,
        r_out = r_out / 1000,
        turns = turns,
        step = step / 1000,
    )
    mm(x) = isinteger(x) ? string(Int64(x)) : string(x)
    isempty(name) &&
        (name = "figure-8 coil, $(mm(2 * r_in))–$(mm(2 * r_out)) mm, $turns turns")

    return NA.NIBSCOIL(
        name, type, c.pos, c.mom, Float64(didt_max),
        Dict{Symbol, Any}(
            :r_in => r_in,
            :r_out => r_out,
            :turns => turns,
            :step => step,
            :source => "built-in",
        ),
    )
end

function Base.show(io::IO, ::MIME"text/plain", c::NA.NIBSCOIL)
    println(io, "NeuroAnalyzer NIBSCOIL ($(c.type))")
    println(io, "  name: $(c.name)")
    println(io, "  dipoles: $(size(c.pos, 1))")
    print(
        io,
        "  dI/dt at 100% MSO: $(isnan(c.didt_max) ? "unknown" : "$(c.didt_max) A/µs")",
    )
    return nothing
end

Base.show(io::IO, c::NA.NIBSCOIL) =
    print(io, "NIBSCOIL($(c.type), $(size(c.pos, 1)) dipoles)")

function Base.show(io::IO, ::MIME"text/plain", m::NA.NIBSMONTAGE)
    println(
        io,
        "NeuroAnalyzer NIBSMONTAGE ($(m.type === :tes ? "TES electrodes" : "TMS coil positions"))",
    )
    isempty(get(m.header, :name, "")) || println(io, "  name: $(m.header[:name])")
    for r in eachrow(m.elements)
        pos =
            all(isfinite, (r.x, r.y, r.z)) ?
            "($(round(r.x; digits = 1)), $(round(r.y; digits = 1)), $(round(r.z; digits = 1))) mm" :
            r.label
        if m.type === :tes
            println(
                io,
                "  $(rpad(r.label, 8)) $(lpad(round(r.current; digits = 3), 7)) mA  channel $(r.channel)  $(r.shape) $(r.width) × $(r.height) mm  at $pos",
            )
        else
            println(
                io,
                "  $(rpad(r.label, 8)) $(isempty(r.coil) ? "coil ?" : r.coil)  dI/dt $(r.didt) A/µs" *
                "$(isnan(r.intensity) ? "" : "  $(r.intensity) % MSO")  at $pos",
            )
        end
    end
    print(io, "  cap: $(m.cap), frame: $(m.frame)")
    return nothing
end

Base.show(io::IO, m::NA.NIBSMONTAGE) =
    print(
        io,
        "NIBSMONTAGE($(m.type), $(DataFrames.nrow(m.elements)) " *
        (m.type === :tes ? "electrode" : "coil position") *
        (DataFrames.nrow(m.elements) == 1 ? ")" : "s)"),
    )

function Base.show(io::IO, ::MIME"text/plain", p::NA.NIBSPROTOCOL)
    println(io, "NeuroAnalyzer NIBSPROTOCOL: $(p.type)$(p.sham ? " (sham)" : "")")
    isempty(get(p.header, :name, "")) || println(io, "  name: $(p.header[:name])")
    println(io, "  montage: $(p.montage)")
    isempty(p.waveform) ||
        println(
            io,
            "  waveform: $(join(["$k = $v" for (k, v) in sort(collect(p.waveform); by = first) if !isnothing(v)], ", "))",
        )
    println(
        io,
        "  duration: $(round(p.duration; digits = 2)) s$(p.ramp_in + p.ramp_out > 0 ? " (ramps: $(p.ramp_in) s, $(p.ramp_out) s)" : "")",
    )
    print(io, "  sessions: $(p.sessions)")
    return nothing
end

Base.show(io::IO, p::NA.NIBSPROTOCOL) =
    print(io, "NIBSPROTOCOL($(p.type), $(round(p.duration; digits = 2)) s)")
