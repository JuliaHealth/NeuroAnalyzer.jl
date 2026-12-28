export dipole_fit

# ------------------------------------------------------------------------------
# Single equivalent current dipole fit, spherical head (concentric shells or homogeneous).
# Coordinates: NeuroAnalyzer uses RAS (x=right, y=anterior, z=superior).
# Forward model: Brody series for the surface potential of a dipole in a
# homogeneous conducting sphere (Neumann BC), its terms scaled by the shell factors for a
# multi-shell sphere; electrodes projected onto the outer sphere.
# ------------------------------------------------------------------------------

"""
    _fit_sphere(P)

Least-squares sphere fit to n×3 points. Returns (center, radius).
"""
function _fit_sphere(P::AbstractMatrix{<:Real})
    A = hcat(2 .* P, ones(size(P, 1)))
    b = vec(sum(abs2, P; dims = 2))
    s = A \ b
    c = s[1:3]
    return c, sqrt(s[4] + sum(abs2, c))
end

"""
    _leadfield(r0, U, R, σ; <keyword arguments>)

Lead field (n_channels × 3) for a dipole in a sphere; the surface potentials are `V = L * q` for dipole moment `q`.

The default is a homogeneous sphere of conductivity `σ`. For concentric multi-shell spheres pass the shell factors `g` (`g[n]` scales the Legendre term of degree `n`, see `_shell_factors()`; `σ` is then the conductivity of the innermost shell).

# Arguments

- `r0::AbstractVector{<:Real}`: dipole position (3-vector, relative to the sphere center, same length unit as `R`)
- `U::AbstractMatrix{<:Real}`: n×3 matrix of unit vectors toward the electrodes
- `R::Real`: sphere radius
- `σ::Real`: conductivity [S/m]
- `nmax::Int=400`: maximum degree of the Legendre series
- `tol::Real=1e-10`: convergence tolerance of the Legendre series
- `g::Union{Nothing, AbstractVector{<:Real}}=nothing`: shell factors for multi-shell spheres; `length(g)` must be ≥ `nmax`

# Returns

- `Matrix{Float64}`: lead field (n_channels × 3)
"""
function _leadfield(
    r0::AbstractVector{<:Real},
    U::AbstractMatrix{<:Real},
    R::Real,
    σ::Real;
    nmax::Int = 400,
    tol::Real = 1e-10,
    g::Union{Nothing, AbstractVector{<:Real}} = nothing,
)::Matrix{Float64}
    isnothing(g) ||
        length(g) >= nmax ||
        throw(ArgumentError("Length of g must be ≥ nmax ($nmax)."))
    nch = size(U, 1)
    ρ = norm(r0)
    L = zeros(nch, 3)
    g1 = isnothing(g) ? 1.0 : Float64(g[1])
    if ρ <= 1e-12
        # only the n = 1 term remains
        @inbounds for i = 1:nch, j = 1:3
            L[i, j] = 3 * g1 * U[i, j]
        end
        return L ./ (4π * σ * R^2)
    end
    r̂1, r̂2, r̂3 = r0[1] / ρ, r0[2] / ρ, r0[3] / ρ
    @inbounds for i = 1:nch
        u1, u2, u3 = U[i, 1], U[i, 2], U[i, 3]
        c = clamp(u1 * r̂1 + u2 * r̂2 + u3 * r̂3, -1.0, 1.0)
        # Σ w m Pₙ (radial part) and Σ w Pₙ' (tangential part) for n ≥ 2
        a = 0.0
        b = 0.0
        # P_0, P_1
        Pm, P = 1.0, c
        # P_0', P_1'
        dPm, dP = 0.0, 1.0
        for n = 1:(nmax - 1)
            Pn = ((2n + 1) * c * P - n * Pm) / (n + 1)
            dPn = dPm + (2n + 1) * P
            Pm, P = P, Pn
            dPm, dP = dP, dPn
            m = n + 1
            w = (2m + 1) / m * (ρ / R)^(m - 1)
            isnothing(g) || (w *= g[m])
            a += w * m * P
            b += w * dP
            abs(w) * m^2 < tol && break
        end
        # n = 1 term (3g₁u, independent of r̂0) + a r̂0 + b t, with tangential part t = u - c r̂0
        ar = a - b * c
        L[i, 1] = (3 * g1 + b) * u1 + ar * r̂1
        L[i, 2] = (3 * g1 + b) * u2 + ar * r̂2
        L[i, 3] = (3 * g1 + b) * u3 + ar * r̂3
    end
    return L ./ (4π * σ * R^2)
end

"""
    _shell_factors(radii, σ, nmax)

Shell factors of a concentric multi-shell sphere: `g[n]` is the ratio of the outer-surface potential of the Legendre term of degree `n` of a source in the innermost shell to that of a homogeneous sphere (conductivity `σ[1]`, outer radius `radii[end]`). `g ≡ 1` for equal conductivities.

# Arguments

- `radii::AbstractVector{<:Real}`: outer radii of the shells, innermost first
- `σ::AbstractVector{<:Real}`: conductivities of the shells, innermost first
- `nmax::Int`: highest degree

# Returns

- `Vector{Float64}`
"""
function _shell_factors(
    radii::AbstractVector{<:Real},
    σ::AbstractVector{<:Real},
    nmax::Int,
)::Vector{Float64}
    N = length(radii)
    length(σ) == N || throw(ArgumentError("radii and σ must have the same length."))
    issorted(radii) && all(>(0), radii) ||
        throw(ArgumentError("radii must be positive and increasing."))
    all(>(0), σ) || throw(ArgumentError("σ must be > 0."))
    # high precision: rⁿ and r⁻⁽ⁿ⁺¹⁾ span many orders of magnitude for large n
    r = big.(radii) ./ big(radii[end])
    s = big.(σ)
    g = zeros(nmax)
    Threads.@threads for n = 1:nmax
        # potential of degree n in shell k: Aₖ rⁿ + Bₖ r⁻⁽ⁿ⁺¹⁾; in shell 1 B₁ = 1/σ₁ (primary source)
        # unknowns: A₁, A₂, B₂, …, A_N, B_N
        M = zeros(BigFloat, 2N - 1, 2N - 1)
        rhs = zeros(BigFloat, 2N - 1)
        iA(k) = k == 1 ? 1 : 2k - 2
        iB(k) = 2k - 1
        f(x) = x^n
        h(x) = x^(-(n + 1))
        df(x) = n * x^(n - 1)
        dh(x) = -(n + 1) * x^(-(n + 2))
        row = 0
        for k = 1:(N - 1)
            x = r[k]
            # continuity of the potential
            row += 1
            M[row, iA(k)] += f(x)
            k == 1 ? (rhs[row] -= h(x) / s[1]) : (M[row, iB(k)] += h(x))
            M[row, iA(k + 1)] -= f(x)
            M[row, iB(k + 1)] -= h(x)
            # continuity of the normal current
            row += 1
            M[row, iA(k)] += s[k] * df(x)
            k == 1 ? (rhs[row] -= dh(x)) : (M[row, iB(k)] += s[k] * dh(x))
            M[row, iA(k + 1)] -= s[k + 1] * df(x)
            M[row, iB(k + 1)] -= s[k + 1] * dh(x)
        end
        # no current leaves the outer surface (r = 1)
        row += 1
        M[row, iA(N)] = df(big(1))
        N == 1 ? (rhs[row] = -dh(big(1)) / s[1]) : (M[row, iB(N)] = dh(big(1)))
        x = M \ rhs
        V = x[iA(N)] + (N == 1 ? 1 / s[1] : x[iB(N)])
        # homogeneous sphere: Vₙ = (2n + 1) / (n σ₁)
        g[n] = Float64(V * n * s[1] / (2n + 1))
    end
    return g
end

# average-reference operator
_avgref(n::Int) = Matrix{Float64}(I, n, n) .- 1 / n

# data D (channels × time points) reduced to at most as many columns as channels, with the same
# D * D' (the residual variance of a fixed dipole depends only on D * D')
_reduce_data(D::Matrix{Float64})::Matrix{Float64} =
    size(D, 2) > size(D, 1) ? permutedims(LinearAlgebra.qr!(permutedims(D)).R) : D

# orthonormal columns with the same span as the columns of L (in place)
_orth!(L::Matrix{Float64})::Matrix{Float64} = Matrix(LinearAlgebra.qr!(L).Q)

# relative residual variance of the data D after the projection on the orthonormal columns of B
function _residual_var(B::AbstractMatrix{Float64}, D::AbstractMatrix{Float64})::Float64
    r = 0.0
    v = 0.0
    e = Vector{Float64}(undef, size(D, 1))
    @inbounds for t in axes(D, 2)
        for i in eachindex(e)
            e[i] = D[i, t]
            v += D[i, t]^2
        end
        for k in axes(B, 2)
            b = view(B, :, k)
            p = _dot(b, e)
            @simd for i in eachindex(e)
                e[i] -= p * b[i]
            end
        end
        @simd for i in eachindex(e)
            r += e[i]^2
        end
    end
    return r / v
end

# relative residual variance for dipole position x, with optimal moments (ρmax: fraction of R)
function _dipole_cost(x, U, R, σ, H, D, ρmax; nmax::Int = 400, g = nothing)
    ρ = norm(x)
    ρ > ρmax * R && return 1.0 + (ρ / R - ρmax) * 10      # soft wall
    return _residual_var(_orth!(H * _leadfield(x, U, R, σ; nmax = nmax, g = g)), D)
end

# minimum of the function f found by the Nelder-Mead method started at each of the positions
# starts (in parallel): position and value
function _best_start(
    f,
    starts::Vector{Vector{Float64}},
    opt,
)::Tuple{Vector{Float64}, Float64}
    xs = similar(starts)
    fs = fill(Inf, length(starts))
    _blas_serial() do
        Threads.@threads for i in eachindex(starts)
            res = Optim.optimize(f, starts[i], Optim.NelderMead(), opt)
            xs[i] = Optim.minimizer(res)
            fs[i] = Optim.minimum(res)
        end
    end
    i = argmin(fs)
    return xs[i], fs[i]
end

"""
    dipole_fit(s, locs; <keyword arguments>)

Fit a single current dipole to EEG data, with a sphere fitted to the channel locations as the head model. By default the sphere has four shells (brain, cerebrospinal fluid, skull, scalp).

A single conductivity `σ` gives a homogeneous sphere, which has no skull: with real data its dipoles are about one third too close to the center of the head, although the goodness of fit is close to 1.

The shape of the head is not taken into account; for localization in the brain use the method with a boundary element model of the head: `dipole_fit(s, file_name, bem, head_mri)`.

# Arguments

- `s::AbstractMatrix{<:Real}`: channels × time points (signal units, e.g. μV)
- `locs::DataFrame`: columns `loc_x`, `loc_y`, `loc_z`, one row per channel (same order as `s`)
- `mode::Symbol=:fixed`:
    - `:fixed`: one position for all time points, moment varies with time;
    - `:moving`: independent fit per time point
- `σ::Union{Real, AbstractVector{<:Real}}=[0.275, 1.654, 0.01, 0.465]`: conductivities of the shells [S/m], innermost first (default: brain, cerebrospinal fluid, skull, scalp); a single number: homogeneous sphere (`radii` is not used)
- `radii::AbstractVector{<:Real}=[80, 82, 87, 92]`: outer radii of the shells, innermost first; only their ratios are used (the outer shell is the sphere fitted to the channel locations)
- `loc_scale::Real=1e-3`: factor converting `locs` units to meters (1e-3 = locs in mm)
- `ρmax::Real=0.95`: max dipole eccentricity (fraction of the radius of the innermost shell)
- `n_grid::Int=7`: grid points per axis for the initial search
- `n_starts::Int=5`: best grid points refined by Nelder-Mead

# Returns

- `NeuroAnalyzer.DIPOLE`:
    - `pos` (n×3 for `:moving`, else 1×3, in `locs` units, original coordinates)
    - `q` (3 × time points)
    - `gof` (goodness of fit, 0–1, per fit)
    - `sphere_center`
    - `sphere_radius`

# See also

`plot_dipole()`, `export_dip()`, `forward()`, `apply_inverse()`

# Examples

```julia
erp = average_epochs(epoch(eeg; marker_value = "s70", offset = 0.2, ep_len = 1))
ch = get_channel(erp; ch = get_channel(erp; type = "eeg"))
# the map at 100 ms (µV → V)
s = erp.data[ch, [vsearch(0.1, erp.epoch_time)], 1] .* 1e-6
d = dipole_fit(s, erp.locs[ch, :])
```
"""
function dipole_fit(
    s::AbstractMatrix{<:Real},
    locs::DataFrame;
    mode::Symbol = :fixed,
    σ::Union{Real, AbstractVector{<:Real}} = [0.275, 1.654, 0.01, 0.465],
    radii::AbstractVector{<:Real} = [80, 82, 87, 92],
    loc_scale::Real = 1e-3,
    ρmax::Real = 0.95,
    n_grid::Int = 7,
    n_starts::Int = 5,
)::NA.DIPOLE
    # validate
    _check_var(mode, [:fixed, :moving], "mode")
    nch, nt = size(s)
    DataFrames.nrow(locs) == nch ||
        throw(ArgumentError("Number of rows in locs must equal number of channels."))
    nch >= 8 || throw(ArgumentError("Too few channels for a stable fit (≥ 8 needed)."))
    0 < ρmax < 1 || throw(ArgumentError("ρmax must be in (0, 1)."))
    if σ isa Real
        σ > 0 || throw(ArgumentError("σ must be > 0."))
    else
        isempty(σ) && throw(ArgumentError("σ must not be empty."))
        length(σ) == length(radii) ||
            throw(ArgumentError("σ and radii must have the same length."))
        issorted(radii) && first(radii) > 0 ||
            throw(ArgumentError("radii must be positive and increasing."))
    end
    loc_scale > 0 || throw(ArgumentError("loc_scale must be > 0."))
    n_grid >= 2 || throw(ArgumentError("n_grid must be ≥ 2."))
    n_starts >= 1 || throw(ArgumentError("n_starts must be ≥ 1."))

    P = Matrix{Float64}(locs[:, [:loc_x, :loc_y, :loc_z]])
    c, R_loc = _fit_sphere(P)
    U = P .- c'
    # project electrodes to sphere surface
    U ./= sqrt.(sum(abs2, U; dims = 2))
    R = R_loc * loc_scale

    # shells: the dipole stays in the innermost one (r1: its radius / R)
    σ1, r1 = σ isa Real ? (σ, 1.0) : (first(σ), first(radii) / last(radii))
    ρm = ρmax * r1
    # degree at which the terms of the most eccentric dipole are negligible
    nmax = clamp(ceil(Int, log(1e-14) / log(ρm)), 20, 400)
    gs = σ isa Real ? nothing : _shell_factors(radii, σ, nmax)
    lf(x) = _leadfield(x, U, R, σ1; nmax = nmax, g = gs)

    H = _avgref(nch)
    # average-referenced data
    D = H * Float64.(s)

    # candidate grid inside the sphere (in meters)
    ax = range(-ρm, ρm; length = n_grid) .* R
    grid = [[x, y, z] for x in ax for y in ax for z in ax if norm([x, y, z]) <= ρm * R]

    # the lead fields of the grid do not depend on the data
    bases = [_orth!(H * lf(x)) for x in grid]
    opt = Optim.Options(; iterations = 500, g_abstol = 1e-8)

    function fit_window(Dw, seeds)
        Dr = _reduce_data(Dw)
        costs = [_residual_var(b, Dr) for b in bases]
        starts = vcat(seeds, grid[sortperm(costs)[1:min(n_starts, length(grid))]])
        best_x, best_f = _best_start(
            x -> _dipole_cost(x, U, R, σ1, H, Dr, ρm; nmax = nmax, g = gs), starts, opt)
        L = H * lf(best_x)
        return best_x, L \ Dw, 1 - best_f
    end

    if mode == :fixed
        x, Q, g = fit_window(D, Vector{Float64}[])
        return NA.DIPOLE(reshape(x ./ loc_scale .+ c, 1, 3), Q, [g], c, R_loc)
    else
        pos = zeros(nt, 3)
        Q = zeros(3, nt)
        gof = zeros(nt)
        prev = Vector{Float64}[]
        for t = 1:nt
            x, q, g = fit_window(D[:, t:t], prev)
            pos[t, :] = x ./ loc_scale .+ c
            Q[:, t] = vec(q)
            gof[t] = g
            prev = [x]
        end
        return NA.DIPOLE(pos, Q, gof, c, R_loc)
    end
end

# ------------------------------------------------------------------------------
# dipole fit with a BEM head model (MEG and/or EEG)
# ------------------------------------------------------------------------------

"""
    dipole_fit(s, file_name, bem, head_mri; <keyword arguments>)

Fit a single equivalent current dipole to MEG and/or EEG data with a boundary element head model (`import_bem()`). The lead field of the dipole is computed at any position inside the inner skull (`forward()`); the sensors (MEG coils, EEG electrodes and reference, device → head transform) are taken from a FIFF measurement file.

1. EEG channels are average-referenced, and projectors (`proj`, e.g. SSP) are applied (data, lead field and noise covariance)
2. the data and the lead field are whitened with the noise covariance (`noise_cov()`, `whitener()`: MEG and EEG separately, rank-reduced by the projectors), which combines channels of different types and units; without it, a single channel type is fitted
3. the cost (residual variance after the least-squares fit of the dipole moment) is evaluated on a grid of positions inside the inner skull (`grid` mm apart, at least `mindist` from the inner skull)
4. the best grid positions are refined (Nelder-Mead), the dipole staying inside the inner skull, at least `mindist` from it; the moment is fitted by least squares, without the component of the lead field with a singular value < 0.2 of the largest (e.g. the radial component in MEG)

# Arguments

- `s::AbstractMatrix{<:Real}`: channels × time points, in the units of NeuroAnalyzer (μV, fT, fT/cm; axial gradiometers, e.g. CTF: fT)
- `file_name::String`: FIFF measurement file of the data (sensors, `forward()`; CTF: with the gradient compensation of the data)
- `bem::NeuroAnalyzer.BEM`: BEM model with its solution (1 layer: MEG only; 3 layers: MEG and EEG)
- `head_mri::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the head frame to the MRI (`coregister()`, `import_trans()`)
- `ch::Vector{String}`: channels of the rows of `s` (MEG and EEG channels of the file)
- `noise::Union{Nothing, NeuroAnalyzer.NOISECOV}=nothing`: noise covariance (`noise_cov()`, with all channels of `ch`)
- `proj::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: projector (channels × channels, in the order of `ch` and the units of the data) applied to the data, the lead field and the noise covariance, e.g. the SSP projectors of the recording (`generate_ssp_projectors()`; the data may already be projected, e.g. `apply_ssp_projectors()`)
- `mode::Symbol=:fixed`: `:fixed` (one position for all time points, moment varies with time) or `:moving` (independent fit per time point)
- `mindist::Real=5.0`: minimum distance of the dipole to the inner skull (mm)
- `grid::Real=10.0`: spacing of the initial grid (mm)
- `n_starts::Int64=5`: best grid positions refined
- `coil_def::String=joinpath(NeuroAnalyzer.res_path, "coil_def.dat")`: MEG coil definitions

# Returns

- `NeuroAnalyzer.DIPOLE`: positions (mm) and moments (nAm) in the head frame (`frame = :head`), goodness of fit (fraction of the variance of the (whitened) data explained), `sphere_center` and `sphere_radius`: sphere fitted to the inner skull (head frame, mm)

# See also

`plot_dipole()`, `export_dip()`, `forward()`, `apply_inverse()`
"""
function dipole_fit(
    s::AbstractMatrix{<:Real},
    file_name::String,
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    ch::Vector{String},
    noise::Union{Nothing, NA.NOISECOV} = nothing,
    proj::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    mode::Symbol = :fixed,
    mindist::Real = 5.0,
    grid::Real = 10.0,
    n_starts::Int64 = 5,
    coil_def::String = joinpath(NA.res_path, "coil_def.dat"),
)::NA.DIPOLE
    size(s, 1) == length(ch) ||
        throw(ArgumentError("s must have one row per channel of ch."))
    _check_transform(head_mri)
    model = _fwd_model_fiff(file_name, bem, head_mri; coil_def = coil_def, ch = ch)
    length(model.labels) == length(ch) ||
        throw(
            ArgumentError(
                "Channels not found in $file_name: $(join(setdiff(ch, model.labels), ", ")).",
            ),
        )
    # rows of s in the order of the model
    order = [findfirst(==(l), ch) for l in model.labels]
    isnothing(proj) || size(proj) == (length(ch), length(ch)) ||
        throw(ArgumentError("proj must be $(length(ch)) × $(length(ch)) (channels of ch)."))
    return _dipole_fit_bem(Float64.(s[order, :]), model, bem, head_mri; noise = noise,
        mode = mode,
        mindist = mindist, grid = grid, n_starts = n_starts,
        proj = isnothing(proj) ? nothing : Float64.(proj[order, order]))
end

"""
    dipole_fit(s, eeg, bem, head_mri; <keyword arguments>)

Fit a single equivalent current dipole to EEG data with a 3-layer boundary element head model, see `dipole_fit(s, file_name, bem, head_mri)`; the electrodes are given by their positions.

# Arguments

- `s::AbstractMatrix{<:Real}`: channels × time points (μV)
- `eeg::DataFrame`: electrodes (rows of `s`): `:label`, `:x`, `:y`, `:z` (mm, head frame)
- `bem::NeuroAnalyzer.BEM`: 3-layer BEM model with its solution
- `head_mri::AbstractMatrix{<:Real}`: 4×4 transform (mm) from the head frame to the MRI
- `noise::Union{Nothing, NeuroAnalyzer.NOISECOV}=nothing`: noise covariance (`noise_cov()`)
- `proj::Union{Nothing, AbstractMatrix{<:Real}}=nothing`: projector (electrodes × electrodes, in the order of `eeg`) applied to the data, the lead field and the noise covariance
- `mode::Symbol=:fixed`: `:fixed` or `:moving`
- `mindist::Real=5.0`: minimum distance of the dipole to the inner skull (mm)
- `grid::Real=10.0`: spacing of the initial grid (mm)
- `n_starts::Int64=5`: best grid positions refined

# Returns

- `NeuroAnalyzer.DIPOLE`: head frame (mm, nAm)

# See also

`plot_dipole()`, `export_dip()`, `forward()`, `apply_inverse()`
"""
function dipole_fit(
    s::AbstractMatrix{<:Real},
    eeg::DataFrame,
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    noise::Union{Nothing, NA.NOISECOV} = nothing,
    proj::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    mode::Symbol = :fixed,
    mindist::Real = 5.0,
    grid::Real = 10.0,
    n_starts::Int64 = 5,
)::NA.DIPOLE
    all(c -> c in names(eeg), ("label", "x", "y", "z")) ||
        throw(ArgumentError("eeg must have the columns label, x, y, z (mm, head frame)."))
    size(s, 1) == DataFrames.nrow(eeg) ||
        throw(ArgumentError("s must have one row per electrode of eeg."))
    isempty(bem.solution) && throw(ArgumentError("bem has no solution (bem_solve())."))
    _check_transform(head_mri)
    model = _fwd_model_eeg(
        Float64.(Matrix(eeg[:, [:x, :y, :z]])),
        String.(eeg.label),
        bem,
        head_mri,
    )
    isnothing(proj) || size(proj) == (size(s, 1), size(s, 1)) ||
        throw(
            ArgumentError(
                "proj must be $(size(s, 1)) × $(size(s, 1)) (electrodes of eeg).",
            ),
        )
    return _dipole_fit_bem(Float64.(s), model, bem, head_mri; noise = noise, mode = mode,
        mindist = mindist, grid = grid, n_starts = n_starts,
        proj = isnothing(proj) ? nothing : Float64.(proj))
end

# least-squares dipole moment for a lead field L (channels × 3) and data D, as MNE-Python:
# the component of the weakest singular value is omitted when it is < 0.2 of the strongest
# (e.g. the radial component in MEG, poorly determined); returns the moments and the residual
# variance fraction
function _dip_lsq(
    L::AbstractMatrix{<:Real},
    D::AbstractMatrix{<:Real},
)::Tuple{Matrix{Float64}, Float64}
    F = LinearAlgebra.svd(L)
    k = _dip_rank(F.S)
    one = F.U[:, 1:k]' * D
    Q = F.V[:, 1:k] * (one ./ F.S[1:k])
    return Q, 1 - sum(abs2, one) / sum(abs2, D)
end

# number of components of the moment to fit, from the singular values of the lead field
_dip_rank(s::AbstractVector{<:Real})::Int64 = s[3] / (s[1] > 0 ? s[1] : 1.0) > 0.2 ? 3 : 2

# left singular vectors of the components to fit (L is overwritten)
function _dip_basis!(L::Matrix{Float64})::Matrix{Float64}
    F = LinearAlgebra.svd!(L)
    return F.U[:, 1:_dip_rank(F.S)]
end

# residual variance fraction of the data D for the components U (_dip_basis!())
function _dip_resid(U::Matrix{Float64}, D::AbstractMatrix{Float64})::Float64
    e = 0.0
    for t in axes(D, 2), k in axes(U, 2)
        e += _dot(view(U, :, k), view(D, :, t))^2
    end
    return 1 - e / sum(abs2, D)
end

# lead field of a position x (mm, MRI frame) from the matrices of the volume (A) and the primary
# (B) currents (_dipole_fit_bem())
function _dip_leadfield(
    x::AbstractVector{<:Real},
    A::Matrix{Float64},
    B::Matrix{Float64},
    model::NamedTuple,
    R::Matrix{Float64},
    head_mri_inv::Matrix{Float64},
)::Matrix{Float64}
    p = (x[1] / 1000, x[2] / 1000, x[3] / 1000)
    G = Matrix{Float64}(undef, size(model.bem_rr, 1), 3)
    _dipole_potential!(G, 0, model.bem_rr, p, R)
    L = A * G
    if model.nmeg > 0
        T = head_mri_inv
        ph = ntuple(i -> T[i, 1] * p[1] + T[i, 2] * p[2] + T[i, 3] * p[3] + T[i, 4], 3)
        gp = zeros(size(B, 2), 3)
        _dipole_field!(gp, 0, model.coils, ph)
        mul!(L, B, gp, 1, 1)
    end
    return L
end

function _dipole_fit_bem(
    D::Matrix{Float64},
    model,
    bem::NA.BEM,
    head_mri::AbstractMatrix{<:Real};
    noise::Union{Nothing, NA.NOISECOV},
    mode::Symbol,
    mindist::Real,
    grid::Real,
    n_starts::Int64,
    proj::Union{Nothing, Matrix{Float64}} = nothing,
)::NA.DIPOLE
    _check_var(mode, [:fixed, :moving], "mode")
    mindist >= 0 || throw(ArgumentError("mindist must be ≥ 0."))
    grid > 0 || throw(ArgumentError("grid must be > 0."))
    n_starts >= 1 || throw(ArgumentError("n_starts must be ≥ 1."))
    nch = length(model.labels)
    nch >= 8 || throw(ArgumentError("Too few channels for a stable fit (≥ 8 needed)."))

    # units of the data, average reference of the EEG rows
    scale = [_FWD_TO_NA[u] for u in model.units]
    H = Matrix{Float64}(LinearAlgebra.I, nch, nch)
    ie = findall(==("eeg"), model.types)
    length(ie) > 1 && (H[ie, ie] .-= 1 / length(ie))
    # projectors (e.g. SSP) after the average reference
    isnothing(proj) || (H = proj * H)

    # whitener of the (average-referenced, projected) noise covariance: rank-reduced, per
    # channel type (whitener())
    if isnothing(noise)
        length(unique(model.types)) == 1 ||
            throw(
                ArgumentError(
                    "Channels of different types need a noise covariance (noise_cov()).",
                ),
            )
        W = H
    else
        all(in(noise.labels), model.labels) ||
            throw(ArgumentError("noise must contain all channels."))
        W = whitener(noise; ch = model.labels, proj = proj, avg_ref = true).W
    end
    Dw = W * D

    # inner skull: positions in the frame of the MRI (mm)
    inner = bem.surfaces[1]
    iv = inner.vertices
    # W * (gain .* scale) = A * (potentials at the vertices) + B * (fields at the coils)
    nm = model.nmeg
    gs = [scale[i] * (i <= nm ? 1e-7 : 1.0) for i = 1:nch]
    A = W * (gs .* model.sol)
    B = W[:, 1:nm] .* gs[1:nm]'
    nm > 0 && !isnothing(model.coils.comp) && (B = B * model.coils.comp)
    Rh = Matrix{Float64}(model.hm[1:3, 1:3])
    Th = Matrix{Float64}(inv(model.hm))
    lf(x) = _dip_leadfield(x, A, B, model, Rh, Th)
    function cost(x, Dt)
        local dmin, inside
        # outside the inner skull or closer than mindist: penalty growing with the distance
        dmin = _vertex_dist(x[1], x[2], x[3], iv)
        inside = _point_inside(x[1], x[2], x[3], iv, inner.faces)
        (inside && dmin >= mindist) ||
            return 1.0 + (inside ? mindist - dmin : mindist + dmin)
        return _dip_resid(_dip_basis!(lf(x)), Dt)
    end

    # grid of starting positions
    g = source_space_volume(inner; pos = grid, mindist = mindist).pos
    Lg = W * (_fwd_gain(model, g ./ 1000) .* scale)
    bases = [_dip_basis!(Lg[:, (3k - 2):(3k)]) for k in axes(g, 1)]
    opt = Optim.Options(; iterations = 1000, g_abstol = 1e-10)

    function fit(Dt, seeds)
        local Dr, gc, starts, best_x, best_f
        Dr = _reduce_data(Dt)
        gc = [_dip_resid(b, Dr) for b in bases]
        starts = vcat(seeds, [g[i, :] for i in sortperm(gc)[1:min(n_starts, length(gc))]])
        best_x, best_f = _best_start(x -> cost(x, Dr), starts, opt)
        return best_x, _dip_lsq(lf(best_x), Dt)[1], 1 - best_f
    end

    mri_head = inv(Matrix{Float64}(head_mri))
    R = mri_head[1:3, 1:3]
    # sphere fitted to the inner skull (head frame) for dipole plots
    sc, sr = _fit_sphere(_apply_transform(mri_head, iv))
    header = Dict{Symbol, Any}(
        :model => "BEM ($(length(bem.surfaces)) layer$(length(bem.surfaces) == 1 ? "" : "s"))",
        :labels => model.labels,
        :channel_type => model.types,
        :whitened => !isnothing(noise),
        :projected => !isnothing(proj),
        :units => "pos: mm, q: nAm",
    )
    # moments: head-frame orientations (as the lead field), A·m → nAm
    if mode === :fixed
        x, Q, gf = fit(Dw, Vector{Float64}[])
        pos = _apply_transform(mri_head, reshape(x, 1, 3))
        _info(
            "Dipole: position $(round.(vec(pos); digits = 1)) mm (head), GOF $(round(gf; digits = 3))",
        )
        return NA.DIPOLE(pos, Q .* 1e9, [gf], sc, sr, :head, header)
    else
        nt = size(D, 2)
        pos = zeros(nt, 3)
        Q = zeros(3, nt)
        gof = zeros(nt)
        prev = Vector{Float64}[]
        for t = 1:nt
            x, q, gf = fit(Dw[:, t:t], prev)
            pos[t, :] = _apply_transform(mri_head, reshape(x, 1, 3))
            Q[:, t] = vec(q) .* 1e9
            gof[t] = gf
            prev = [x]
        end
        return NA.DIPOLE(pos, Q, gof, sc, sr, :head, header)
    end
end

# numbers for display: 3 significant digits
_show_r(x::Real)::String = string(round(x; sigdigits = 3))
_show_v(v::AbstractVector{<:Real})::String = "[" * join(_show_r.(v), ", ") * "]"
_show_gof(g::AbstractVector{<:Real}; mean::Bool = true)::String =
    isempty(g) ? "none" :
    length(g) == 1 ? _show_r(g[1]) :
    "$(_show_r(minimum(g)))–$(_show_r(maximum(g)))" *
    (mean ? " (mean $(_show_r(sum(g) / length(g))))" : "")

function Base.show(io::IO, ::MIME"text/plain", d::NA.DIPOLE)
    np = size(d.pos, 1)
    nt = size(d.q, 2)
    qn = [LinearAlgebra.norm(c) for c in eachcol(d.q)]
    println(
        io,
        "NeuroAnalyzer DIPOLE ($(np == 1 ? "fixed" : "moving")$(d.frame === :unknown ? "" : ", frame: $(d.frame)"))",
    )
    if np == 1
        println(io, "  position: $(_show_v(d.pos[1, :]))")
    else
        println(io, "  positions: $np (one per time point)")
    end
    println(io, "  time points: $nt")
    if nt == 1
        println(io, "  moment: $(_show_v(d.q[:, 1])) (magnitude $(_show_r(qn[1])))")
    else
        println(io, "  moment magnitude: $(_show_r(minimum(qn)))–$(_show_r(maximum(qn)))")
    end
    println(io, "  GOF: $(_show_gof(d.gof))")
    print(
        io,
        "  sphere: center $(_show_v(d.sphere_center)), radius $(_show_r(d.sphere_radius))",
    )
    return nothing
end

Base.show(io::IO, d::NA.DIPOLE) = print(
    io,
    "DIPOLE($(size(d.pos, 1) == 1 ? "fixed" : "moving"), $(size(d.q, 2)) time point" *
    "$(size(d.q, 2) == 1 ? "" : "s"), GOF $(_show_gof(d.gof; mean = false)))",
)
