export nibs_model

# positions of the TES model: the standard 61 positions of the 10-10 system (on or inside the
# head circle)
const _NIBS_MODEL_CAP = [
    # 10-20 positions first
    "Fp1", "Fpz", "Fp2", "F7", "F3", "Fz", "F4", "F8", "T7", "C3", "Cz", "C4", "T8",
    "P7", "P3", "Pz", "P4", "P8", "O1", "Oz", "O2",
    "AF7", "AF3", "AFz", "AF4", "AF8", "F5", "F1", "F2", "F6",
    "FT7", "FC5", "FC3", "FC1", "FCz", "FC2", "FC4", "FC6", "FT8",
    "C5", "C1", "C2", "C6",
    "TP7", "CP5", "CP3", "CP1", "CPz", "CP2", "CP4", "CP6", "TP8",
    "P5", "P1", "P2", "P6", "PO7", "PO3", "POz", "PO4", "PO8",
]

# Legendre polynomials P₀(x) … Pₙ(x) (row k + 1: degree k)
function _legendre_all(x::AbstractVector{<:Real}, n::Int64)::Matrix{Float64}
    P = ones(n + 1, length(x))
    n >= 1 && (P[2, :] .= x)
    for k = 1:(n - 1)
        @. P[k + 2, :] = ((2k + 1) * x * P[k + 1, :] - k * P[k, :]) / (k + 1)
    end
    return P
end

"""
    _sphere_coefs(radii, σ, nmax)

Coefficients of the potential of a unit current (1 A) injected at a point of the outer surface of a concentric multi-shell sphere (Rush & Driscoll 1968). In shell `k` the Legendre term of degree `n` of the potential is `(Aₙₖ rⁿ + Bₙₖ r⁻⁽ⁿ⁺¹⁾) Pₙ(cos γ)` (`r`: radius as a fraction of the outer radius, `γ`: angle from the injection point; `B = 0` in the innermost shell); the potential and the normal current are continuous at the boundaries, the normal current density at the outer surface is that of the injected current (term `n = 0`: cancels for currents summing to 0). The coefficients are returned as the values of the terms at the boundaries of the shells (finite in `Float64` for large `n`): `a[n, k] = Aₙₖ rₖⁿ` (outer boundary) and `b[n, k] = Bₙₖ rₖ₋₁⁻⁽ⁿ⁺¹⁾` (inner boundary), in V/A.

# Arguments

- `radii::AbstractVector{<:Real}`: outer radii of the shells in m, innermost first
- `σ::AbstractVector{<:Real}`: conductivities of the shells in S/m, innermost first
- `nmax::Int64`: highest degree

# Returns

Named tuple:

- `a::Matrix{Float64}`: coefficients of `rⁿ`, degrees × shells
- `b::Matrix{Float64}`: coefficients of `r⁻⁽ⁿ⁺¹⁾`, degrees × shells (column 1: 0)
- `r::Vector{Float64}`: radii of the shells (fraction of the outer radius)
- `R::Float64`: outer radius in m
"""
function _sphere_coefs(
    radii::AbstractVector{<:Real},
    σ::AbstractVector{<:Real},
    nmax::Int64,
)::@NamedTuple{a::Matrix{Float64}, b::Matrix{Float64}, r::Vector{Float64}, R::Float64}
    N = length(radii)
    R = big(radii[end])
    # high precision: rⁿ and r⁻⁽ⁿ⁺¹⁾ span many orders of magnitude for large n
    r = big.(radii) ./ R
    s = big.(σ)
    a = zeros(nmax, N)
    b = zeros(nmax, N)
    iA(k) = k == 1 ? 1 : 2k - 2
    iB(k) = 2k - 1
    Threads.@threads for n = 1:nmax
        # unknowns: A₁, A₂, B₂, …, A_N, B_N
        M = zeros(BigFloat, 2N - 1, 2N - 1)
        rhs = zeros(BigFloat, 2N - 1)
        row = 0
        for k = 1:(N - 1)
            x = r[k]
            # continuity of the potential
            row += 1
            M[row, iA(k)] += x^n
            k == 1 || (M[row, iB(k)] += x^(-(n + 1)))
            M[row, iA(k + 1)] -= x^n
            M[row, iB(k + 1)] -= x^(-(n + 1))
            # continuity of the normal current
            row += 1
            M[row, iA(k)] += s[k] * n * x^(n - 1)
            k == 1 || (M[row, iB(k)] -= s[k] * (n + 1) * x^(-(n + 2)))
            M[row, iA(k + 1)] -= s[k + 1] * n * x^(n - 1)
            M[row, iB(k + 1)] += s[k + 1] * (n + 1) * x^(-(n + 2))
        end
        # outer surface (r = 1): σ_N ∂V/∂r = 1 (unit normal current, scaled below)
        row += 1
        M[row, iA(N)] = s[N] * n
        N == 1 || (M[row, iB(N)] = -s[N] * (n + 1))
        rhs[row] = 1
        x = M \ rhs
        # current density of the Legendre term of degree n of a point current I at the
        # surface: I (2n + 1) / (4π R²); σ ∂V/∂r = σ / R ∂V/∂ρ
        K = (2n + 1) / (4 * big(π) * R)
        for k = 1:N
            a[n, k] = Float64(K * x[iA(k)] * r[k]^n)
            k == 1 || (b[n, k] = Float64(K * x[iB(k)] * r[k - 1]^(-(n + 1))))
        end
    end
    return (a = a, b = b, r = Float64.(r), R = Float64(radii[end]))
end

# shell of the radius ρ (fraction of the outer radius; r: radii of the shells, fractions of the
# outer radius): on a boundary of two shells (to rounding errors, e.g. points placed at a radius
# of a shell): the inner shell
_sphere_shell(r::AbstractVector{<:Real}, ρ::Real)::Int64 =
    something(findfirst(x -> ρ <= x + 1e-12, r), length(r))

"""
    _sphere_radial(co, ρ)

Legendre coefficients of the potential of a unit current injected at the surface of a concentric multi-shell sphere (`_sphere_coefs()`) at the radius `ρ` (fraction of the outer radius; on a boundary of two shells: in the inner shell): `V(ρ, γ) = Σ c[n] Pₙ(cos γ)`, `∂V/∂r = Σ d[n] Pₙ(cos γ)`, `V / r = Σ h[n] Pₙ(cos γ)` (for the tangential component of the field; finite at the center).

# Arguments

- `co::NamedTuple`: coefficients (`_sphere_coefs()`)
- `ρ::Real`: radius (fraction of the outer radius, `[0, 1]`)

# Returns

Named tuple:

- `c::Vector{Float64}`: potential (V/A)
- `d::Vector{Float64}`: radial derivative of the potential (V/m/A)
- `h::Vector{Float64}`: potential divided by the radius (V/m/A)
"""
function _sphere_radial(
    co::NamedTuple,
    ρ::Real,
)::@NamedTuple{c::Vector{Float64}, d::Vector{Float64}, h::Vector{Float64}}
    nmax, N = size(co.a)
    k = _sphere_shell(co.r, ρ)
    rk = co.r[k]
    rk1 = k == 1 ? 0.0 : co.r[k - 1]
    c = zeros(nmax)
    d = zeros(nmax)
    h = zeros(nmax)
    for n = 1:nmax
        # terms divided by ρ: A: a (ρ / rₖ)ⁿ⁻¹ / rₖ, B: b (rₖ₋₁ / ρ)ⁿ⁺¹ / ρ
        tA = co.a[n, k] * (ρ / rk)^(n - 1) / rk
        tB = k == 1 ? 0.0 : co.b[n, k] * (rk1 / ρ)^(n + 1) / ρ
        c[n] = ρ * (tA + tB)
        d[n] = (n * tA - (n + 1) * tB) / co.R
        h[n] = (tA + tB) / co.R
    end
    return (c = c, d = d, h = h)
end

"""
    _sphere_injection(radii, σ, nmax, ρ)

Potential of a unit current (1 A) injected at a point of the outer surface of a concentric multi-shell sphere (Rush & Driscoll 1968): `c[n]` (V/A) is the coefficient of the Legendre term of degree `n` (`n = 1 … nmax`; the term `n = 0` cancels for currents summing to 0) at the radius `ρ` (fraction of the outer radius): `V(ρ, γ) = Σ c[n] Pₙ(cos γ)`, `γ`: angle from the injection point; `d[n]` (V/m/A): coefficient of the radial derivative `∂V/∂r = Σ d[n] Pₙ(cos γ)` (on a boundary of two shells: in the inner shell). See `_sphere_coefs()`.

# Arguments

- `radii::AbstractVector{<:Real}`: outer radii of the shells in m, innermost first
- `σ::AbstractVector{<:Real}`: conductivities of the shells in S/m, innermost first
- `nmax::Int64`: highest degree
- `ρ::Real`: radius (fraction of the outer radius, `[0, 1]`)

# Returns

Named tuple:

- `c::Vector{Float64}`: potential
- `d::Vector{Float64}`: radial derivative of the potential
"""
function _sphere_injection(
    radii::AbstractVector{<:Real},
    σ::AbstractVector{<:Real},
    nmax::Int64,
    ρ::Real,
)::@NamedTuple{c::Vector{Float64}, d::Vector{Float64}}
    s = _sphere_radial(_sphere_coefs(radii, σ, nmax), ρ)
    return (c = s.c, d = s.d)
end

"""
    _sphere_tes(u, ue, current, a, radii, σ, ρ, nmax)

Potential and electric field of TES electrodes on a concentric multi-shell sphere at points at the radii `ρ` (fraction of the outer radius): each electrode is a disk (Legendre coefficients of a uniform disk); the field is `E = −∇V`: radial component from the radial derivative of the series, tangential component from `∂Pₙ(cos γ)/∂γ` (direction away from the electrode: `(cos γ u − uₑ) / sin γ`; `P′ₙ₊₁ = P′ₙ₋₁ + (2n + 1) Pₙ`).

# Arguments

- `u::AbstractMatrix{<:Real}`: points: unit vectors (rows; at the center: any unit vector)
- `ue::AbstractMatrix{<:Real}`: electrodes: unit vectors (rows)
- `current::AbstractVector{<:Real}`: currents of the electrodes in A
- `a::AbstractVector{<:Real}`: angular radii of the electrodes (rad)
- `radii::AbstractVector{<:Real}`: outer radii of the shells in m, innermost first
- `σ::AbstractVector{<:Real}`: conductivities of the shells in S/m, innermost first
- `ρ::Union{Real, AbstractVector{<:Real}}`: radius of the points (fraction of the outer radius), one for all points or one per point
- `nmax::Int64`: highest degree

# Returns

Named tuple:

- `v::Vector{Float64}`: potential (V)
- `e::Matrix{Float64}`: electric field (V/m), points × 3 (x, y, z)
"""
function _sphere_tes(
    u::AbstractMatrix{<:Real},
    ue::AbstractMatrix{<:Real},
    current::AbstractVector{<:Real},
    a::AbstractVector{<:Real},
    radii::AbstractVector{<:Real},
    σ::AbstractVector{<:Real},
    ρ::Union{Real, AbstractVector{<:Real}},
    nmax::Int64;
    co::NamedTuple = _sphere_coefs(radii, σ, nmax),
)::@NamedTuple{v::Vector{Float64}, e::Matrix{Float64}}
    np = size(u, 1)
    ρv = ρ isa Real ? fill(Float64(ρ), np) : Float64.(ρ)
    length(ρv) == np ||
        throw(ArgumentError("Length of ρ must be equal to the number of points."))
    # radial coefficients of each point (computed once per radius)
    ρu = unique(ρv)
    rad = [_sphere_radial(co, x) for x in ρu]
    ri = indexin(ρv, ρu)
    # Legendre coefficients of uniform disks: (Pₙ₋₁(cos α) − Pₙ₊₁(cos α)) / ((2n + 1)(1 − cos α))
    f = Vector{Vector{Float64}}(undef, size(ue, 1))
    for k in axes(ue, 1)
        ca = cos(a[k])
        Pa = _legendre_all([ca], nmax + 1)
        f[k] = [(Pa[n, 1] - Pa[n + 2, 1]) / ((2n + 1) * (1 - ca)) for n = 1:nmax]
    end
    v = zeros(np)
    e = zeros(np, 3)
    Threads.@threads for i = 1:np
        c, d, h = rad[ri[i]].c, rad[ri[i]].d, rad[ri[i]].h
        u1, u2, u3 = u[i, 1], u[i, 2], u[i, 3]
        for k in axes(ue, 1)
            fk = f[k]
            x = clamp(u1 * ue[k, 1] + u2 * ue[k, 2] + u3 * ue[k, 3], -1, 1)
            # Legendre series: potential, radial derivative and the tangential part
            # (E_γ t̂ = (1 / r) Σ cₙ fₙ P′ₙ(x) (x u − uₑ)); P′ₙ₊₁ = P′ₙ₋₁ + (2n + 1) Pₙ
            Pm, P = 1.0, x
            dPm, dP = 0.0, 1.0
            vk = 0.0
            dr = 0.0
            g = 0.0
            for n = 1:nmax
                w = fk[n]
                vk += c[n] * w * P
                dr += d[n] * w * P
                g += h[n] * w * dP
                Pm, P = P, ((2n + 1) * x * P - n * Pm) / (n + 1)
                dPm, dP = dP, dPm + (2n + 1) * Pm
            end
            ik = current[k]
            v[i] += ik * vk
            e[i, 1] += ik * (-dr * u1 + g * (x * u1 - ue[k, 1]))
            e[i, 2] += ik * (-dr * u2 + g * (x * u2 - ue[k, 2]))
            e[i, 3] += ik * (-dr * u3 + g * (x * u3 - ue[k, 3]))
        end
    end
    return (v = v, e = e)
end

"""
    _sphere_tms(r0, pos, mom, didt)

Electric field induced by a TMS coil (magnetic dipoles) in a spherically symmetric conductor (center at the origin): by reciprocity, the component of the field along a direction `q` at `r₀` is `−dI/dt` × the magnetic flux through the coil of a unit current dipole `q` at `r₀`, `Φ = Σₖ mₖ · B(rₖ)` (`mₖ`: dipole moments of the coil per ampere); outside a spherically symmetric conductor `B` of a current dipole has the closed form of Sarvas (1987), independent of the conductivities. The field has no radial component, is 0 at the center and does not depend on the conductivities and radii of the shells (Heller & van Hulsteyn 1992).

# Arguments

- `r0::AbstractMatrix{<:Real}`: points inside the sphere in m, points × 3
- `pos::AbstractMatrix{<:Real}`: coil dipole positions in m (outside the sphere), dipoles × 3
- `mom::AbstractMatrix{<:Real}`: coil dipole moments per ampere (A·m²/A), dipoles × 3
- `didt::Real`: rate of change of the coil current in A/s

# Returns

- `Matrix{Float64}`: electric field in V/m, points × 3

# References

1. Sarvas J. Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. Physics in Medicine & Biology. 1987;32(1):11–22.
2. Heller L, van Hulsteyn DB. Brain stimulation using electromagnetic sources: theoretical aspects. Biophysical Journal. 1992;63(1):129–38.
"""
function _sphere_tms(
    r0::AbstractMatrix{<:Real},
    pos::AbstractMatrix{<:Real},
    mom::AbstractMatrix{<:Real},
    didt::Real,
)::Matrix{Float64}
    np = size(r0, 1)
    e = zeros(np, 3)
    # μ₀ / 4π
    c = -1e-7 * didt
    Threads.@threads for i = 1:np
        x1, x2, x3 = r0[i, 1], r0[i, 2], r0[i, 3]
        e1 = e2 = e3 = 0.0
        @inbounds for k in axes(pos, 1)
            r1, r2, r3 = pos[k, 1], pos[k, 2], pos[k, 3]
            m1, m2, m3 = mom[k, 1], mom[k, 2], mom[k, 3]
            a1, a2, a3 = r1 - x1, r2 - x2, r3 - x3
            an = sqrt(a1^2 + a2^2 + a3^2)
            rn = sqrt(r1^2 + r2^2 + r3^2)
            ar = a1 * r1 + a2 * r2 + a3 * r3
            # Sarvas: F = a (r a + r² − r₀·r), ∇F = (a²/r + a·r/a + 2a + 2r) r − (a + 2r + a·r/a) r₀
            F = an * (rn * an + rn^2 - (x1 * r1 + x2 * r2 + x3 * r3))
            cr = an^2 / rn + ar / an + 2an + 2rn
            c0 = an + 2rn + ar / an
            g1, g2, g3 = cr * r1 - c0 * x1, cr * r2 - c0 * x2, cr * r3 - c0 * x3
            # m · B(q) = (−F (m × r₀) + (m · ∇F) (r × r₀)) · q / F²
            mg = m1 * g1 + m2 * g2 + m3 * g3
            e1 += (-F * (m2 * x3 - m3 * x2) + mg * (r2 * x3 - r3 * x2)) / F^2
            e2 += (-F * (m3 * x1 - m1 * x3) + mg * (r3 * x1 - r1 * x3)) / F^2
            e3 += (-F * (m1 * x2 - m2 * x1) + mg * (r1 * x2 - r2 * x1)) / F^2
        end
        e[i, 1], e[i, 2], e[i, 3] = c * e1, c * e2, c * e3
    end
    return e
end

"""
    nibs_model(m; <keyword arguments>)

Model the electric potential and the electric field of a TES montage, or the electric field induced by a TMS coil.

The potential is computed at the standard 61 positions of the 10-10 system (and at the electrodes of the montage outside them, e.g. TP9), generated on a unit sphere (`locs_generate()`); the electrodes of the montage are placed by their labels (10-10 positions), several anodes or cathodes (high-definition montages) are supported.

TMS (`m.type === :tms`, one coil position, `model = :sphere`): the coil (`coil`, `nibs_coil()`; magnetic dipoles) is centered over the position of the montage (label), its windings `distance` above the scalp, the handle (y axis of the coil) towards the position `ydir` (default: backwards); the field is induced by the change of the coil current (`didt` of the montage, A/µs; if NaN: `intensity` (% MSO) × `didt_max` of the coil); in a spherically symmetric head the induced field has a closed form (reciprocity with the magnetic field of a current dipole, Sarvas 1987): it is tangential (no radial component), 0 at the center and independent of the conductivities and radii of the shells (Heller & van Hulsteyn 1992); there is no potential (`potential = nothing`); field in V/m. The coil file of the montage (`coil` column, e.g. SimNIBS `.ccd`) is not read.

Models:

- `:sphere` (default): concentric multi-shell sphere (default: brain, CSF, skull and scalp, radii 80, 82, 87 and 92 mm, conductivities of SimNIBS: 0.275, 1.654, 0.01 and 0.465 S/m); analytical solution of the potential of currents injected at the surface (Legendre series, Rush & Driscoll 1968); each electrode is a disk of the area of the electrode (`width` × `height` of the montage; electrodes without a size: 10 mm diameter), so that the potential under the electrodes is finite; the potential and the electric field (`E = −∇V`: radial component from the series, tangential components from the derivatives of the Legendre polynomials) are computed on the scalp (`depth = 0`) or at a depth below it (e.g. `depth = 12`: the surface of the brain of the default model; on a boundary of two shells: in the inner shell, e.g. in the brain); potentials in V, field in V/m; the potential and the field inside the head (e.g. in the brain) are computed at the points `points` (the same solution at any radius)
- `:planar`: planar point-source model: superposition of the contributions of the electrodes, `I / (r + 1)` (`I`: current in mA, `r`: distance from the electrode in the plane of the map); arbitrary units, electrode sizes and the head model not used

# Arguments

- `m::NeuroAnalyzer.NIBSMONTAGE`: TES montage (`nibs_montage()`), labels of the 10-10 system, e.g. `nibs_montage(; anode = "F3", cathode = "Fp2", current = 2)`, or TMS montage with one coil position, e.g. `nibs_montage(; type = :tms, label = "C3", ydir = "CP5", didt = 100)`
- `model::Symbol=:sphere`: `:sphere` or `:planar`
- `radii::AbstractVector{<:Real}=[80, 82, 87, 92]`: outer radii of the shells in mm, innermost first (`:sphere`)
- `conductivity::AbstractVector{<:Real}=[0.275, 1.654, 0.01, 0.465]`: conductivities of the shells in S/m, innermost first (`:sphere`)
- `depth::Real=0`: depth below the scalp in mm at which the potential is computed (`:sphere`)
- `nmax::Int64=300`: highest degree of the Legendre series (`:sphere`)
- `points::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: points inside the head (e.g. in the brain: closer than `radii[1]` to the center) at which the potential and the electric field are computed (`:sphere`): points × 3 in mm, origin at the center of the sphere (x: right, y: anterior, z: superior; e.g. `[0 0 40]`: 40 mm above the center, below Cz)
- `coil::Union{Nothing, NeuroAnalyzer.NIBSCOIL}=nothing`: TMS coil (`nibs_coil()`); `nothing`: the built-in figure-8 coil (`nibs_coil(:fig8)`)
- `plot::Bool=false`: if `true`, plot a topographical map
- `quantity::Union{Nothing, Symbol}=nothing`: quantity of the map: `:potential`, `:field` (magnitude of the electric field) or `:radial` (radial component of the field, positive: outwards) (`:field` and `:radial`: `:sphere`; TMS: `:field` only); `nothing`: `:potential` (TES) or `:field` (TMS)
- `cmap::Symbol=:bluesreds`: color map of the map (e.g. `:YlOrRd` for `quantity = :field`)

# Returns

Named tuple:

- `labels::Vector{String}`: positions (10-10 labels)
- `potential::Union{Nothing, Vector{Float64}}`: potential at the positions (`:sphere`: V, `:planar`: arbitrary units; TMS: `nothing`)
- `field::Union{Nothing, Matrix{Float64}}`: electric field (V/m), positions × 3 (x: right, y: anterior, z: superior) (`:sphere`)
- `field_magnitude::Union{Nothing, Vector{Float64}}`: magnitude of the electric field (V/m) (`:sphere`)
- `field_radial::Union{Nothing, Vector{Float64}}`: radial component of the electric field (V/m, positive: outwards, i.e. current leaving the brain) (`:sphere`)
- `points::Union{Nothing, NamedTuple}`: potential and electric field at the points `points` (`points` given): `potential::Union{Nothing, Vector{Float64}}` (V; TMS: `nothing`), `field::Matrix{Float64}` (V/m, points × 3), `field_magnitude::Vector{Float64}` (V/m), `field_radial::Vector{Float64}` (V/m, positive: outwards), `shell::Vector{Int64}` (shell of the point, 1: innermost, e.g. the brain; on a boundary of two shells: the inner shell)
- `locs::DataFrame`: positions (unit sphere; polar coordinates of the map)
- `fig::Union{Nothing, GLMakie.Figure}`: topographical map (`plot = true`)

# See also

`nibs_montage()`, `nibs_protocol()`, `nibs_coil()`, `run_simnibs()`

# Examples

```julia
m = nibs_montage(; anode = "C3", cathode = "Fp2", current = 2)
r = nibs_model(m)
nibs_model(m; plot = true)
```

# References

1. Rush S, Driscoll DA. Current distribution in the brain from surface electrodes. Anesthesia & Analgesia. 1968;47(6):717–23.
2. Sarvas J. Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. Physics in Medicine & Biology. 1987;32(1):11–22.
3. Heller L, van Hulsteyn DB. Brain stimulation using electromagnetic sources: theoretical aspects. Biophysical Journal. 1992;63(1):129–38.
"""
function nibs_model(
    m::NA.NIBSMONTAGE;
    model::Symbol = :sphere,
    radii::AbstractVector{<:Real} = [80, 82, 87, 92],
    conductivity::AbstractVector{<:Real} = [0.275, 1.654, 0.01, 0.465],
    depth::Real = 0,
    nmax::Int64 = 300,
    points::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    coil::Union{Nothing, NA.NIBSCOIL} = nothing,
    plot::Bool = false,
    quantity::Union{Nothing, Symbol} = nothing,
    cmap::Symbol = :bluesreds,
)::@NamedTuple{
    labels::Vector{String},
    potential::Union{Nothing, Vector{Float64}},
    field::Union{Nothing, Matrix{Float64}},
    field_magnitude::Union{Nothing, Vector{Float64}},
    field_radial::Union{Nothing, Vector{Float64}},
    points::Union{
        Nothing,
        @NamedTuple{
            potential::Union{Nothing, Vector{Float64}},
            field::Matrix{Float64},
            field_magnitude::Vector{Float64},
            field_radial::Vector{Float64},
            shell::Vector{Int64},
        },
    },
    locs::DataFrame,
    fig::Union{Nothing, GLMakie.Figure},
}
    # validate
    tms = m.type === :tms
    _check_var(model, [:sphere, :planar], "model")
    isnothing(quantity) && (quantity = tms ? :field : :potential)
    _check_var(quantity, [:potential, :field, :radial], "quantity")
    if tms
        DataFrames.nrow(m.elements) == 1 || throw(
            ArgumentError(
                "A TMS montage must have one coil position ($(DataFrames.nrow(m.elements)) given).",
            ),
        )
        model === :sphere || throw(ArgumentError("TMS requires model = :sphere."))
        quantity === :field ||
            throw(
                ArgumentError(
                    "TMS: quantity must be :field (the induced field has no potential and no radial component).",
                ),
            )
        isnothing(coil) && (coil = nibs_coil(:fig8))
    end
    if model === :sphere
        isempty(radii) && throw(ArgumentError("radii must not be empty."))
        length(conductivity) == length(radii) ||
            throw(ArgumentError("radii and conductivity must have the same length."))
        all(>(0), radii) && all(>(0), diff(radii)) ||
            throw(ArgumentError("radii must be positive and increasing."))
        all(>(0), conductivity) || throw(ArgumentError("conductivity must be > 0."))
        0 <= depth < radii[end] ||
            throw(ArgumentError("depth must be in [0, $(radii[end])) mm."))
        nmax >= 10 || throw(ArgumentError("nmax must be ≥ 10."))
    end
    if !isnothing(points)
        model === :sphere || throw(ArgumentError("points requires model = :sphere."))
        size(points, 2) == 3 ||
            throw(ArgumentError("points must have 3 columns (x, y, z)."))
        all(isfinite, points) || throw(ArgumentError("points must be finite."))
        all(<=(radii[end]), sqrt.(sum(abs2, points; dims = 2))) ||
            throw(
                ArgumentError(
                    "points must be inside the head (≤ $(radii[end]) mm from the center).",
                ),
            )
    end
    el = m.elements

    # cap: the standard 61 positions of the 10-10 system and the electrodes of the montage,
    # generated on the unit sphere (locs_generate(), no messages)
    clabels = copy(_NIBS_MODEL_CAP)
    # positions of the montage: electrodes or the coil position (and the handle direction)
    pos_lab = tms ? filter(!isempty, [el.label[1], el.ydir[1]]) : el.label
    tms && length(pos_lab) == 2 && lowercase(pos_lab[1]) == lowercase(pos_lab[2]) &&
        throw(ArgumentError("ydir must be a position other than the coil position."))
    for l in pos_lab
        any(==(lowercase(l)), lowercase.(clabels)) || push!(clabels, l)
    end
    locs = _initialize_locs()
    for l in clabels
        push!(locs, (l, zeros(8)...))
    end
    locs = _silent(() -> locs_generate(locs))
    # labels without a 10-10 position: coordinates not generated (0, 0, 0)
    for (l, r) in zip(locs.label, eachrow(locs))
        r.loc_x == 0 && r.loc_y == 0 && r.loc_z == 0 &&
            throw(
                ArgumentError(
                    "Electrode location $l is not a position of the 10-10 system.",
                ),
            )
    end
    # positions at the same place (aliases, e.g. an electrode T3 of the montage and T7 of the
    # cap): one of them is kept, the electrode of the montage if it is one of them
    el_lab = lowercase.(pos_lab)
    key(r) = round.((r.loc_x, r.loc_y, r.loc_z); digits = 6) .+ 0.0
    keep = trues(DataFrames.nrow(locs))
    for i = 1:DataFrames.nrow(locs), j = 1:(i - 1)
        keep[j] && keep[i] && key(locs[i, :]) == key(locs[j, :]) || continue
        drop = lowercase(locs.label[i]) in el_lab ? j : i
        lowercase(locs.label[drop]) in el_lab &&
            throw(
                ArgumentError(
                    "Electrodes $(locs.label[j]) and $(locs.label[i]) are at the same position.",
                ),
            )
        keep[drop] = false
    end
    locs = locs[keep, :]
    clabels = String.(locs.label)
    ch_n = length(clabels)

    # cap position of each electrode
    el_ch = [findfirst(==(lowercase(l)), lowercase.(clabels)) for l in el.label]
    allunique(el_ch) || throw(ArgumentError("Electrodes must be at different locations."))

    pts = nothing
    if model === :sphere && tms
        u = Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]])
        u ./= sqrt.(sum(abs2, u; dims = 2))
        # coil frame: z axis away from the head, y axis (handle) towards ydir (default: backwards)
        cz = u[el_ch[1], :]
        yd =
            isempty(el.ydir[1]) ? [0.0, -1.0, 0.0] :
            u[findfirst(==(lowercase(el.ydir[1])), lowercase.(clabels)), :]
        cy = yd .- sum(yd .* cz) .* cz
        # handle direction along the normal (e.g. backwards at Oz): upwards
        if sqrt(sum(abs2, cy)) < 1e-6
            cy = [0.0, 0.0, 1.0] .- cz[3] .* cz
        end
        cy ./= sqrt(sum(abs2, cy))
        cx = [
            cy[2] * cz[3] - cy[3] * cz[2],
            cy[3] * cz[1] - cy[1] * cz[3],
            cy[1] * cz[2] - cy[2] * cz[1],
        ]
        rot = hcat(cx, cy, cz)
        # coil dipoles in the head (m): windings `distance` above the scalp
        cpos = coil.pos * rot' .+ ((radii[end] + el.distance[1]) / 1000) .* cz'
        cmom = coil.mom * rot'
        # dI/dt (A/µs → A/s)
        didt = el.didt[1]
        if isnan(didt)
            (isnan(el.intensity[1]) || isnan(coil.didt_max)) && throw(
                ArgumentError(
                    "TMS: didt of the montage, or intensity of the montage and didt_max of the coil, must be given.",
                ),
            )
            didt = el.intensity[1] / 100 * coil.didt_max
        end
        v = nothing
        field = _sphere_tms(u .* ((radii[end] - depth) / 1000), cpos, cmom, didt * 1e6)
        field_magnitude = vec(sqrt.(sum(abs2, field; dims = 2)))
        field_radial = vec(sum(field .* u; dims = 2))
        if !isnothing(points)
            pm = Matrix{Float64}(points)
            pr = vec(sqrt.(sum(abs2, pm; dims = 2)))
            pf = _sphere_tms(pm ./ 1000, cpos, cmom, didt * 1e6)
            pu = pm ./ pr
            pu[pr .== 0, :] .= [0.0 0.0 1.0]
            pts = (
                potential = nothing,
                field = pf,
                field_magnitude = vec(sqrt.(sum(abs2, pf; dims = 2))),
                field_radial = vec(sum(pf .* pu; dims = 2)),
                shell = [_sphere_shell(radii ./ radii[end], x / radii[end]) for x in pr],
            )
        end
    elseif model === :sphere
        # unit vectors of the positions
        u = Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]])
        u ./= sqrt.(sum(abs2, u; dims = 2))
        # electrodes: disks of the area of the electrodes; angular radius α
        a = [
            (
                e.shape === :ellipse ? sqrt(e.width * e.height) / 2 :
                isfinite(e.width) && isfinite(e.height) ? sqrt(e.width * e.height / π) :
                5.0
            ) / radii[end]
            for e in eachrow(el)
        ]
        # mA → A, mm → m
        co = _sphere_coefs(Float64.(radii) ./ 1000, Float64.(conductivity), nmax)
        sol = _sphere_tes(
            u, u[el_ch, :], el.current ./ 1000, a, Float64.(radii) ./ 1000,
            Float64.(conductivity), 1 - depth / radii[end], nmax; co = co,
        )
        v = sol.v
        field = sol.e
        field_magnitude = vec(sqrt.(sum(abs2, field; dims = 2)))
        field_radial = vec(sum(field .* u; dims = 2))
        # potential and field at the points inside the head
        if !isnothing(points)
            pm = Matrix{Float64}(points)
            pr = vec(sqrt.(sum(abs2, pm; dims = 2)))
            # unit vectors (at the center: any direction)
            pu = pm ./ pr
            pu[pr .== 0, :] .= [0.0 0.0 1.0]
            ps = _sphere_tes(
                pu, u[el_ch, :], el.current ./ 1000, a, Float64.(radii) ./ 1000,
                Float64.(conductivity), pr ./ radii[end], nmax; co = co,
            )
            pts = (
                potential = ps.v,
                field = ps.e,
                field_magnitude = vec(sqrt.(sum(abs2, ps.e; dims = 2))),
                field_radial = vec(sum(ps.e .* pu; dims = 2)),
                shell = [_sphere_shell(radii ./ radii[end], x / radii[end]) for x in pr],
            )
        end
    else
        # positions in the plane of the map (azimuthal equidistant projection of locs_generate():
        # head circle, radius 1: Fpz, T7, Oz; electrodes below it, e.g. TP10, outside it)
        xy = [pol2cart(r.loc_radius, r.loc_theta) for r in eachrow(locs)]
        loc_x = first.(xy)
        loc_y = last.(xy)
        # superposition of the electrodes; distance +1: finite at the electrode itself
        v = zeros(ch_n)
        for (ch, i) in zip(el_ch, el.current)
            r =
                [hypot(loc_x[idx] - loc_x[ch], loc_y[idx] - loc_y[ch]) for idx = 1:ch_n] .+
                1
            v .+= i ./ r
        end
        v[el_ch] .= el.current
        field = nothing
        field_magnitude = nothing
        field_radial = nothing
    end

    fig = nothing
    if plot
        if quantity === :potential
            q, unit, qn = v, model === :sphere ? "V" : "A.U.", ""
        else
            model === :sphere ||
                throw(ArgumentError("quantity = :$quantity requires model = :sphere."))
            q, unit, qn =
                quantity === :field ? (field_magnitude, "V/m", "|E|, ") :
                (field_radial, "V/m", "radial E, ")
        end
        # EEG-type object holding the values as a constant 2-sample signal
        obj = create_object(; data_type = "eeg")
        create_data!(obj; data = reshape(repeat(q, 1, 2), ch_n, 2, 1), fs = 1, type = "eeg")
        obj.header.recording[:label] = clabels
        obj.locs = locs
        where =
            model === :sphere ? (depth > 0 ? "$depth mm below the scalp" : "scalp") :
            "planar"
        if tms
            ttl = "TMS model ($qn$where): $(el.label[1]), dI/dt $(round(didt; digits = 1)) A/µs"
        else
            an = el.label[el.current .> 0]
            ca = el.label[el.current .< 0]
            ttl = "TES model ($qn$where): $(join(an, ", ")) (+) / $(join(ca, ", ")) (−)"
        end
        fig = plot_topo(
            obj; ch = "eeg", tpos = 0, title = ttl, nmethod = :none,
            cb_title = "[$unit]",
            cmap = cmap,
        )
    end

    return (
        labels = clabels,
        potential = v,
        field = field,
        field_magnitude = field_magnitude,
        field_radial = field_radial,
        points = pts,
        locs = locs,
        fig = fig,
    )
end
