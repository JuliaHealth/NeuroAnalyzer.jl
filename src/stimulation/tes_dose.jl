export tdcs_dose
export tacs_dose
export tpcs_dose

"""
    tdcs_dose(; <keyword arguments>)

Calculate charge, current density, and charge density for tDCS stimulation.

# Arguments

- `current::Real`: stimulation current in mA; must be > 0
- `pad_area::Real`: electrode pad area in cm²; must be > 0
- `duration::Real`: stimulation duration in seconds; must be > 0

# Returns

Named tuple:

- `charge::Float64`: total delivered charge in C
- `current_density::Float64`: current density in A/m²
- `charge_density::Float64`: delivered charge density in kC/m²

# See also

`tacs_dose()`, `tpcs_dose()`

# Examples

```julia
# 2 mA, 35 cm², 20 min
tdcs_dose(; current = 2, pad_area = 35, duration = 1200)
```

# References

1. Chhatbar PY, George MS, Kautz SA, Feng W. Quantitative reassessment of safety limits of tDCS for two animal studies. Brain Stimulation. 2017;10(5):1011–2.
"""
function tdcs_dose(;
    current::Real,
    pad_area::Real,
    duration::Real,
)::@NamedTuple{
    charge::Float64,
    current_density::Float64,
    charge_density::Float64,
}
    # validate
    current > 0 || throw(ArgumentError("current must be > 0."))
    pad_area > 0 || throw(ArgumentError("pad_area must be > 0."))
    duration > 0 || throw(ArgumentError("duration must be > 0."))

    # Unit conversions:
    #   current:   mA → A    (÷ 1_000)
    #   pad_area:  cm² → m²  (÷ 10_000)
    #   charge:    C  → kC   (÷ 1_000)
    i_A = current / 1_000
    a_m2 = pad_area / 10_000

    # [A × s = C]
    charge = i_A * duration
    # [A/m²]
    current_density = i_A / a_m2
    # [kC/m²]
    charge_density = (charge / 1_000) / a_m2

    return (; charge, current_density, charge_density)
end

"""
    tacs_dose(; <keyword arguments>)

Calculate charge, current density, and charge density for tACS stimulation.

The effective current is the mean absolute current over one cycle of the waveform `(current / 2) × sin(2πft + φ) + offset`, integrated with Simpson's rule (1000 points per cycle). The charge is the effective current × `duration`.

# Arguments

- `current::Real`: peak-to-peak stimulation current in mA; must be > 0
- `pad_area::Real`: electrode pad area in cm²; must be > 0
- `duration::Real`: stimulation duration in seconds; must be > 0
- `offset::Real`: DC current offset in μA
- `frequency::Real`: sinusoidal frequency in Hz; must be > 0
- `phase::Real`: phase shift in degrees

# Returns

Named tuple:

- `charge::Float64`: total delivered charge in C
- `current_density::Float64`: current density in A/m²
- `charge_density::Float64`: delivered charge density in kC/m²

# See also

`tdcs_dose()`, `tpcs_dose()`

# Examples

```julia
tacs_dose(; current = 2, pad_area = 35, duration = 1200, offset = 0, frequency = 10,
    phase = 0)
```
"""
function tacs_dose(;
    current::Real,
    pad_area::Real,
    duration::Real,
    offset::Real,
    frequency::Real,
    phase::Real,
)::@NamedTuple{
    charge::Float64,
    current_density::Float64,
    charge_density::Float64,
}
    # validate
    current > 0 || throw(ArgumentError("current must be > 0."))
    pad_area > 0 || throw(ArgumentError("pad_area must be > 0."))
    duration > 0 || throw(ArgumentError("duration must be > 0."))
    frequency > 0 || throw(ArgumentError("frequency must be > 0."))

    # mean absolute current over one cycle [mA]
    # (current is peak-to-peak: amplitude = current / 2; offset μA → mA)
    period = 1 / frequency
    t = collect(range(0, period; length = 1001))
    i_cycle = abs.(generate_sine(frequency, t, current / 2, phase) .+ offset / 1_000)
    eff_current = Simpson.simpson(i_cycle, t) / period

    cycles = frequency * duration
    _info("Number of cycles: $cycles")
    _info("Effective current: $eff_current mA")

    # unit conversions: mA → A (÷ 1_000), cm² → m² (÷ 10_000)
    i_A = eff_current / 1_000
    a_m2 = pad_area / 10_000

    charge = i_A * duration
    current_density = i_A / a_m2
    charge_density = (charge / 1_000) / a_m2

    return (; charge, current_density, charge_density)
end

"""
    tpcs_dose(; <keyword arguments>)

Calculate charge, current density, and charge density for tPCS stimulation.

The effective current is computed as `current × (pw / isi)`, i.e. scaled by the duty cycle.

# Arguments

- `current::Real`: pulse current in mA; must be > 0
- `pad_area::Real`: electrode pad area in cm²; must be > 0
- `duration::Real`: stimulation duration in seconds; must be > 0
- `pw::Real`: pulse width in ms; must be > 0 and < `isi`
- `isi::Real`: inter-stimulus interval in ms; must be > `pw`

# Returns

Named tuple:

- `charge::Float64`: total delivered charge in C
- `current_density::Float64`: current density in A/m²
- `charge_density::Float64`: delivered charge density in kC/m²

# See also

`tacs_dose()`, `tdcs_dose()`

# Examples

```julia
tpcs_dose(; current = 2, pad_area = 35, duration = 1200, pw = 0.2, isi = 0.5)
```
"""
function tpcs_dose(;
    current::Real,
    pad_area::Real,
    duration::Real,
    pw::Real,
    isi::Real,
)::@NamedTuple{
    charge::Float64,
    current_density::Float64,
    charge_density::Float64,
}
    # validate
    current > 0 || throw(ArgumentError("current must be > 0."))
    pad_area > 0 || throw(ArgumentError("pad_area must be > 0."))
    duration > 0 || throw(ArgumentError("duration must be > 0."))
    pw > 0 || throw(ArgumentError("pw must be > 0."))
    isi > pw || throw(ArgumentError("isi must be > pw."))

    # convert pulse timings from ms → s
    pw_s = pw / 1_000
    isi_s = isi / 1_000

    cycles = duration / isi_s
    # duty-cycle–weighted effective current [mA]
    eff_current = current * (pw_s / isi_s)
    _info("Number of cycles: $cycles")
    _info("Effective current: $eff_current mA")

    # unit conversions: mA → A (÷ 1_000), cm² → m² (÷ 10_000)
    i_A = eff_current / 1_000
    a_m2 = pad_area / 10_000

    charge = i_A * duration
    current_density = i_A / a_m2
    charge_density = (charge / 1_000) / a_m2

    return (; charge, current_density, charge_density)
end

# electrode area in cm² (sizes in mm): rectangle, ellipse; custom shapes: rectangle of the
# width and height
_nibs_area(shape::Symbol, w::Real, h::Real)::Float64 =
    (shape === :ellipse ? π / 4 : 1.0) * w * h / 100

# time at full current of a TES protocol (s): linear ramps count half; sham: the ramps only
_nibs_dose_time(p::NA.NIBSPROTOCOL)::Float64 =
    p.sham ? (p.ramp_in + p.ramp_out) / 2 : p.duration - (p.ramp_in + p.ramp_out) / 2

# dose of each electrode of a TES protocol: f(|current|, area, time) → named tuple
function _nibs_dose(p::NA.NIBSPROTOCOL, type::Symbol, f::Function)::DataFrame
    p.type === type ||
        throw(ArgumentError("protocol must be a $type protocol (type: $(p.type))."))
    el = p.montage.elements
    t = _nibs_dose_time(p)
    t > 0 || throw(
        ArgumentError("The protocol delivers no current (duration at full current: 0 s)."),
    )
    area = [_nibs_area(r.shape, r.width, r.height) for r in eachrow(el)]
    d = [
        r.current == 0 ? (charge = 0.0, current_density = 0.0, charge_density = 0.0) :
        f(abs(r.current), area[i], t) for (i, r) in enumerate(eachrow(el))
    ]
    return DataFrame(
        :label => el.label,
        :current => el.current,
        :area => area,
        :charge => [x.charge for x in d],
        :current_density => [x.current_density for x in d],
        :charge_density => [x.charge_density for x in d],
    )
end

"""
    tdcs_dose(p)

Calculate the charge, current density and charge density of each electrode of a tDCS protocol.

The electrode area is computed from its shape and size (rectangle: width × height, ellipse: π/4 × width × height). Linear ramps count as half the current; a sham protocol delivers the ramps only.

# Arguments

- `p::NeuroAnalyzer.NIBSPROTOCOL`: tDCS protocol (`nibs_protocol()`)

# Returns

- `DataFrame`: one row per electrode: `:label`, `:current` (mA), `:area` (cm²), `:charge` (C), `:current_density` (A/m²), `:charge_density` (kC/m²)

# See also

`tacs_dose()`, `tpcs_dose()`
"""
tdcs_dose(p::NA.NIBSPROTOCOL)::DataFrame =
    _nibs_dose(p, :tDCS, (i, a, t) -> tdcs_dose(; current = i, pad_area = a, duration = t))

"""
    tacs_dose(p)

Calculate the charge, current density and charge density of each electrode of a tACS protocol.

The current of each electrode of the montage is its amplitude (peak-to-peak: 2 × current); frequency, phase and offset (mA) are taken from the protocol waveform. The electrode area is computed from its shape and size (rectangle: width × height, ellipse: π/4 × width × height). Linear ramps count as half the current; a sham protocol delivers the ramps only.

# Arguments

- `p::NeuroAnalyzer.NIBSPROTOCOL`: tACS protocol (`nibs_protocol()`)

# Returns

- `DataFrame`: one row per electrode: `:label`, `:current` (mA), `:area` (cm²), `:charge` (C), `:current_density` (A/m²), `:charge_density` (kC/m²)

# See also

`tdcs_dose()`, `tpcs_dose()`
"""
tacs_dose(p::NA.NIBSPROTOCOL)::DataFrame = _nibs_dose(
    p,
    :tACS,
    (i, a, t) -> tacs_dose(;
        current = 2 * i,
        pad_area = a,
        duration = t,
        offset = 1_000 * p.waveform[:offset],
        frequency = p.waveform[:frequency],
        phase = p.waveform[:phase],
    ),
)

"""
    tpcs_dose(p)

Calculate the charge, current density and charge density of each electrode of a tPCS protocol.

Pulse width and interval are taken from the protocol waveform. The electrode area is computed from its shape and size (rectangle: width × height, ellipse: π/4 × width × height). Linear ramps count as half the current; a sham protocol delivers the ramps only.

# Arguments

- `p::NeuroAnalyzer.NIBSPROTOCOL`: tPCS protocol (`nibs_protocol()`)

# Returns

- `DataFrame`: one row per electrode: `:label`, `:current` (mA), `:area` (cm²), `:charge` (C), `:current_density` (A/m²), `:charge_density` (kC/m²)

# See also

`tacs_dose()`, `tdcs_dose()`
"""
tpcs_dose(p::NA.NIBSPROTOCOL)::DataFrame = _nibs_dose(
    p,
    :tPCS,
    (i, a, t) -> tpcs_dose(;
        current = i,
        pad_area = a,
        duration = t,
        pw = p.waveform[:pw],
        isi = p.waveform[:isi],
    ),
)
