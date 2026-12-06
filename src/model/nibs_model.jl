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
    _sphere_injection(radii, σ, nmax, ρ)

Potential of a unit current (1 A) injected at a point of the outer surface of a concentric multi-shell sphere (Rush & Driscoll 1968): `c[n]` (V/A) is the coefficient of the Legendre term of degree `n` (`n = 1 … nmax`; the term `n = 0` cancels for currents summing to 0) at the radius `ρ` (fraction of the outer radius): `V(ρ, γ) = Σ c[n] Pₙ(cos γ)`, `γ`: angle from the injection point; `d[n]` (V/m/A): coefficient of the radial derivative `∂V/∂r = Σ d[n] Pₙ(cos γ)` (on a boundary of two shells: in the inner shell). In each shell the potential of degree `n` is `Aₙ rⁿ + Bₙ r⁻⁽ⁿ⁺¹⁾` (`B = 0` in the innermost shell); the potential and the normal current are continuous at the boundaries; the normal current density at the outer surface is that of the injected current.

# Arguments

- `radii::AbstractVector{<:Real}`: outer radii of the shells in m, innermost first
- `σ::AbstractVector{<:Real}`: conductivities of the shells in S/m, innermost first
- `nmax::Int64`: highest degree
- `ρ::Real`: radius (fraction of the outer radius, `(0, 1]`)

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
    N = length(radii)
    R = big(radii[end])
    # high precision: rⁿ and r⁻⁽ⁿ⁺¹⁾ span many orders of magnitude for large n
    r = big.(radii) ./ R
    s = big.(σ)
    p = big(ρ)
    # shell of the radius ρ
    sh = something(findfirst(x -> p <= x, r), N)
    c = zeros(nmax)
    d = zeros(nmax)
    for n = 1:nmax
        # unknowns: A₁, A₂, B₂, …, A_N, B_N
        M = zeros(BigFloat, 2N - 1, 2N - 1)
        rhs = zeros(BigFloat, 2N - 1)
        iA(k) = k == 1 ? 1 : 2k - 2
        iB(k) = 2k - 1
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
        v = x[iA(sh)] * p^n + (sh == 1 ? big(0) : x[iB(sh)] * p^(-(n + 1)))
        dv = x[iA(sh)] * n * p^(n - 1) - (sh == 1 ? big(0) : x[iB(sh)] * (n + 1) * p^(-(n + 2)))
        # current density of the Legendre term of degree n of a point current I at the
        # surface: I (2n + 1) / (4π R²); σ ∂V/∂r = σ / R ∂V/∂ρ
        c[n] = Float64((2n + 1) / (4 * big(π) * R) * v)
        d[n] = Float64((2n + 1) / (4 * big(π) * R^2) * dv)
    end
    return (c = c, d = d)
end

"""
    _sphere_tes(u, ue, current, a, radii, σ, ρ, nmax)

Potential and electric field of TES electrodes on a concentric multi-shell sphere at points at the radius `ρ` (fraction of the outer radius): each electrode is a disk (Legendre coefficients of a uniform disk); the field is `E = −∇V`: radial component from the radial derivative of the series, tangential component from `∂Pₙ(cos γ)/∂γ` (direction away from the electrode: `(cos γ u − uₑ) / sin γ`; `P′ₙ₊₁ = P′ₙ₋₁ + (2n + 1) Pₙ`).

# Arguments

- `u::AbstractMatrix{<:Real}`: points: unit vectors (rows)
- `ue::AbstractMatrix{<:Real}`: electrodes: unit vectors (rows)
- `current::AbstractVector{<:Real}`: currents of the electrodes in A
- `a::AbstractVector{<:Real}`: angular radii of the electrodes (rad)
- `radii::AbstractVector{<:Real}`: outer radii of the shells in m, innermost first
- `σ::AbstractVector{<:Real}`: conductivities of the shells in S/m, innermost first
- `ρ::Real`: radius of the points (fraction of the outer radius)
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
    ρ::Real,
    nmax::Int64,
)::@NamedTuple{v::Vector{Float64}, e::Matrix{Float64}}
    cd = _sphere_injection(radii, σ, nmax, ρ)
    r = ρ * radii[end]
    np = size(u, 1)
    v = zeros(np)
    e = zeros(np, 3)
    for k in axes(ue, 1)
        ca = cos(a[k])
        Pa = _legendre_all([ca], nmax + 1)
        # Legendre coefficients of a uniform disk: (Pₙ₋₁(cos α) − Pₙ₊₁(cos α)) / ((2n + 1)(1 − cos α))
        f = [(Pa[n, 1] - Pa[n + 2, 1]) / ((2n + 1) * (1 - ca)) for n = 1:nmax]
        x = clamp.(u * ue[k, :], -1, 1)
        P = _legendre_all(x, nmax)
        # derivatives P′ₙ(x)
        dP = zeros(nmax + 1, np)
        nmax >= 1 && (dP[2, :] .= 1)
        for n = 1:(nmax - 1)
            @. dP[n + 2, :] = dP[n, :] + (2n + 1) * P[n + 1, :]
        end
        vk = vec(sum((cd.c .* f) .* P[2:end, :]; dims = 1))
        dr = vec(sum((cd.d .* f) .* P[2:end, :]; dims = 1))
        # tangential: E_γ t̂ = (1 / r) Σ cₙ fₙ P′ₙ(x) (x u − uₑ)
        g = vec(sum((cd.c .* f) .* dP[2:end, :]; dims = 1)) ./ r
        v .+= current[k] .* vk
        e .+= current[k] .* (-dr .* u .+ g .* (x .* u .- ue[k, :]'))
    end
    return (v = v, e = e)
end

"""
    nibs_model(m; <keyword arguments>)

Model the electric potential and the electric field of a TES montage.

The potential is computed at the standard 61 positions of the 10-10 system (and at the electrodes of the montage outside them, e.g. TP9), generated on a unit sphere (`locs_generate()`); the electrodes of the montage are placed by their labels (10-10 positions), several anodes or cathodes (high-definition montages) are supported.

Models:

- `:sphere` (default): concentric multi-shell sphere (default: brain, CSF, skull and scalp, radii 80, 82, 87 and 92 mm, conductivities of SimNIBS: 0.275, 1.654, 0.01 and 0.465 S/m); analytical solution of the potential of currents injected at the surface (Legendre series, Rush & Driscoll 1968); each electrode is a disk of the area of the electrode (`width` × `height` of the montage; electrodes without a size: 10 mm diameter), so that the potential under the electrodes is finite; the potential and the electric field (`E = −∇V`: radial component from the series, tangential components from the derivatives of the Legendre polynomials) are computed on the scalp (`depth = 0`) or at a depth below it (e.g. `depth = 12`: the surface of the brain of the default model; on a boundary of two shells: in the inner shell, e.g. in the brain); potentials in V, field in V/m
- `:planar`: planar point-source model: superposition of the contributions of the electrodes, `I / (r + 1)` (`I`: current in mA, `r`: distance from the electrode in the plane of the map); arbitrary units, electrode sizes and the head model not used

# Arguments

- `m::NeuroAnalyzer.NIBSMONTAGE`: TES montage (`nibs_montage()`), labels of the 10-10 system, e.g. `nibs_montage(; anode = "F3", cathode = "Fp2", current = 2)`
- `model::Symbol=:sphere`: `:sphere` or `:planar`
- `radii::AbstractVector{<:Real}=[80, 82, 87, 92]`: outer radii of the shells in mm, innermost first (`:sphere`)
- `conductivity::AbstractVector{<:Real}=[0.275, 1.654, 0.01, 0.465]`: conductivities of the shells in S/m, innermost first (`:sphere`)
- `depth::Real=0`: depth below the scalp in mm at which the potential is computed (`:sphere`)
- `nmax::Int64=300`: highest degree of the Legendre series (`:sphere`)
- `plot::Bool=false`: if `true`, plot a topographical map
- `quantity::Symbol=:potential`: quantity of the map: `:potential`, `:field` (magnitude of the electric field) or `:radial` (radial component of the field, positive: outwards) (`:field` and `:radial`: `:sphere`)

# Returns

Named tuple:

- `labels::Vector{String}`: positions (10-10 labels)
- `potential::Vector{Float64}`: potential at the positions (`:sphere`: V, `:planar`: arbitrary units)
- `field::Union{Nothing, Matrix{Float64}}`: electric field (V/m), positions × 3 (x: right, y: anterior, z: superior) (`:sphere`)
- `field_magnitude::Union{Nothing, Vector{Float64}}`: magnitude of the electric field (V/m) (`:sphere`)
- `field_radial::Union{Nothing, Vector{Float64}}`: radial component of the electric field (V/m, positive: outwards, i.e. current leaving the brain) (`:sphere`)
- `locs::DataFrame`: positions (unit sphere; polar coordinates of the map)
- `fig::Union{Nothing, GLMakie.Figure}`: topographical map (`plot = true`)

# References

1. Rush S, Driscoll DA. Current distribution in the brain from surface electrodes. Anesthesia & Analgesia. 1968;47(6):717–23.
"""
function nibs_model(
    m::NeuroAnalyzer.NIBSMONTAGE;
    model::Symbol = :sphere,
    radii::AbstractVector{<:Real} = [80, 82, 87, 92],
    conductivity::AbstractVector{<:Real} = [0.275, 1.654, 0.01, 0.465],
    depth::Real = 0,
    nmax::Int64 = 300,
    plot::Bool = false,
    quantity::Symbol = :potential,
)::NamedTuple
    # validate
    m.type === :tes || throw(ArgumentError("m must be a TES montage."))
    _check_var(model, [:sphere, :planar], "model")
    _check_var(quantity, [:potential, :field, :radial], "quantity")
    if model === :sphere
        isempty(radii) && throw(ArgumentError("radii must not be empty."))
        length(conductivity) == length(radii) ||
            throw(ArgumentError("radii and conductivity must have the same length."))
        all(>(0), radii) && all(>(0), diff(radii)) ||
            throw(ArgumentError("radii must be positive and increasing."))
        all(>(0), conductivity) || throw(ArgumentError("conductivity must be > 0."))
        0 <= depth < radii[end] || throw(ArgumentError("depth must be in [0, $(radii[end])) mm."))
        nmax >= 10 || throw(ArgumentError("nmax must be ≥ 10."))
    end
    el = m.elements

    # cap: the standard 61 positions of the 10-10 system and the electrodes of the montage,
    # generated on the unit sphere (locs_generate(), no messages)
    clabels = copy(_NIBS_MODEL_CAP)
    for l in el.label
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
            throw(ArgumentError("Electrode location $l is not a position of the 10-10 system."))
    end
    # positions at the same place (aliases, e.g. an electrode T3 of the montage and T7 of the
    # cap): one of them is kept, the electrode of the montage if it is one of them
    el_lab = lowercase.(el.label)
    key(r) = round.((r.loc_x, r.loc_y, r.loc_z); digits = 6) .+ 0.0
    keep = trues(DataFrames.nrow(locs))
    for i in 1:DataFrames.nrow(locs), j in 1:(i - 1)
        keep[j] && keep[i] && key(locs[i, :]) == key(locs[j, :]) || continue
        drop = lowercase(locs.label[i]) in el_lab ? j : i
        lowercase(locs.label[drop]) in el_lab &&
            throw(ArgumentError("Electrodes $(locs.label[j]) and $(locs.label[i]) are at the same position."))
        keep[drop] = false
    end
    locs = locs[keep, :]
    clabels = String.(locs.label)
    ch_n = length(clabels)

    # cap position of each electrode
    el_ch = [findfirst(==(lowercase(l)), lowercase.(clabels)) for l in el.label]
    allunique(el_ch) || throw(ArgumentError("Electrodes must be at different locations."))

    if model === :sphere
        # unit vectors of the positions
        u = Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]])
        u ./= sqrt.(sum(abs2, u; dims = 2))
        # electrodes: disks of the area of the electrodes; angular radius α
        a = [
            (e.shape === :ellipse ? sqrt(e.width * e.height) / 2 :
             isfinite(e.width) && isfinite(e.height) ? sqrt(e.width * e.height / π) : 5.0) / radii[end]
            for e in eachrow(el)
        ]
        # mA → A, mm → m
        sol = _sphere_tes(
            u, u[el_ch, :], el.current ./ 1000, a, Float64.(radii) ./ 1000,
            Float64.(conductivity), 1 - depth / radii[end], nmax,
        )
        v = sol.v
        field = sol.e
        field_magnitude = vec(sqrt.(sum(abs2, field; dims = 2)))
        field_radial = vec(sum(field .* u; dims = 2))
    else
        # positions in the plane of the map (azimuthal equidistant projection of locs_generate():
        # head circle, radius 1: Fpz, T7, Oz; electrodes below it, e.g. TP10, outside it)
        xy = [pol2cart(r.loc_radius, r.loc_theta) for r in eachrow(locs)]
        loc_x = first.(xy)
        loc_y = last.(xy)
        # superposition of the electrodes; distance +1: finite at the electrode itself
        v = zeros(ch_n)
        for (ch, i) in zip(el_ch, el.current)
            r = [hypot(loc_x[idx] - loc_x[ch], loc_y[idx] - loc_y[ch]) for idx = 1:ch_n] .+ 1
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
            model === :sphere || throw(ArgumentError("quantity = :$quantity requires model = :sphere."))
            q, unit, qn = quantity === :field ? (field_magnitude, "V/m", "|E|, ") : (field_radial, "V/m", "radial E, ")
        end
        # EEG-type object holding the values as a constant 2-sample signal
        obj = create_object(; data_type = "eeg")
        create_data!(obj; data = reshape(repeat(q, 1, 2), ch_n, 2, 1), fs = 1, type = "eeg")
        obj.header.recording[:label] = clabels
        obj.locs = locs
        an = el.label[el.current .> 0]
        ca = el.label[el.current .< 0]
        ttl = "TES model ($qn$(model === :sphere ? (depth > 0 ? "$depth mm below the scalp" : "scalp") : "planar")): " *
              "$(join(an, ", ")) (+) / $(join(ca, ", ")) (−)"
        fig = plot_topo(obj; ch = "eeg", tpos = 0, title = ttl, nmethod = :none, cb_title = "[$unit]")
    end

    return (
        labels = clabels,
        potential = v,
        field = field,
        field_magnitude = field_magnitude,
        field_radial = field_radial,
        locs = locs,
        fig = fig,
    )
end
