using DataFrames
using LinearAlgebra
using Random
using NeuroAnalyzer.Statistics
using GLMakie

@info "Test: efield2d()"
r = efield2d([1, -1], [25, 75], [50, 50])
@test size(r.norm_e) == (100, 100)
# charge positions [x, y]: columns 25 and 75 of row 50
@test r.qq[1] ≈ [range(-1, 1, 100)[25], range(-1, 1, 100)[50]]
@test r.qq[2] ≈ [range(-1, 1, 100)[75], range(-1, 1, 100)[50]]
# unit field direction, no NaN at the charge positions
@test !any(isnan, r.ex) && !any(isnan, r.ey)
@test hypot(r.ex[10, 10], r.ey[10, 10]) ≈ 1
@test_throws ArgumentError efield2d([1, -1], [25, 75], [50])
@test_throws ArgumentError efield2d([1], [101], [50])

@info "Test: nibs_model()"
# multi-shell sphere: coefficients of a homogeneous sphere (2n + 1) / (4π R σ n); equal
# conductivities of the shells: homogeneous sphere (also inside); Legendre series (Abel-damped)
# vs the closed form of a point current at the surface
R, σ = 0.092, 0.33
c1 = NA._sphere_injection([R], [σ], 400, 1.0).c
@test c1 ≈ [(2n + 1) / (4π * R * σ * n) for n = 1:400]
@test NA._sphere_injection([0.08, 0.082, 0.087, R], fill(σ, 4), 50, 0.5).c ≈
      NA._sphere_injection([R], [σ], 50, 0.5).c
t, x = 0.99, cos.([0.5, 1.0, 2.0, 3.0])
P = NA._legendre_all(x, 3000)
c1 = NA._sphere_injection([R], [σ], 3000, 1.0).c
@test vec(sum((c1 .* t .^ (1:3000)) .* P[2:end, :]; dims = 1)) ≈
      @. (
    2 * (1 / sqrt(1 - 2x * t + t^2) - 1) + log(2 / (1 - x * t + sqrt(1 - 2x * t + t^2)))
) / (4π * σ * R)
# electric field = −∇V (finite differences: tangential and radial), 4 shells, in the brain
unitv(x) = x ./ sqrt(sum(abs2, x))
radii, cnd = [0.08, 0.082, 0.087, R], [0.275, 1.654, 0.01, 0.465]
ue = permutedims(hcat(unitv([-0.5, 0.7, 0.5]), unitv([0.5, 0.8, 0.3])))
tes(u, ρ) = NA._sphere_tes(u, ue, [0.002, -0.002], [0.3, 0.3], radii, cnd, ρ, 300)
p0, ρ0, h = unitv([0.2, 0.3, 0.9]), 0.7, 1e-5
e0 = tes(reshape(p0, 1, 3), ρ0).e[1, :]
t1 = unitv([1.0, 0, 0] .- p0[1] .* p0)
gt =
    -(
        tes(reshape(unitv(p0 .+ h .* t1), 1, 3), ρ0).v[1] -
        tes(reshape(unitv(p0 .- h .* t1), 1, 3), ρ0).v[1]
    ) / (2h * ρ0 * R)
@test gt ≈ sum(e0 .* t1) rtol = 1e-6
gr =
    -(tes(reshape(p0, 1, 3), ρ0 + 1e-6).v[1] - tes(reshape(p0, 1, 3), ρ0 - 1e-6).v[1]) /
    (2e-6 * R)
@test gr ≈ sum(e0 .* p0) rtol = 1e-6
# montage: potentials (V) at the 61 positions; antisymmetric under the anode and the cathode;
# smaller at the surface of the brain (skull); plot
m = nibs_montage(; anode = "F3", cathode = "Fp2", current = 2, width = 50, height = 70)
r = nibs_model(m)
@test length(r.labels) == 61 && length(r.potential) == 61 && isnothing(r.fig)
f3, fp2 = findfirst(==("F3"), r.labels), findfirst(==("Fp2"), r.labels)
@test r.potential[f3] > 0.1
@test r.potential[fp2] ≈ -r.potential[f3] rtol = 1e-6
b = nibs_model(m; depth = 12, plot = true)
@test 0 < b.potential[f3] < r.potential[f3] / 2 && b.fig isa GLMakie.Figure
# field (V/m) at the surface of the brain: magnitude, radial component; maps of the field
@test size(b.field) == (61, 3) &&
      b.field_magnitude ≈ vec(sqrt.(sum(abs2, b.field; dims = 2)))
@test 0.1 < maximum(b.field_magnitude) < 2 &&
      all(abs.(b.field_radial) .<= b.field_magnitude .+ 1e-12)
@test nibs_model(m; depth = 12, plot = true, quantity = :field).fig isa GLMakie.Figure
@test nibs_model(m; depth = 12, plot = true, quantity = :field, cmap = :inferno).fig isa
      GLMakie.Figure
@test nibs_model(m; depth = 12, plot = true, quantity = :radial).fig isa GLMakie.Figure
# field in the head at 3-D points: the same as the map at the cap positions on the surface of the
# brain; −∇V (finite differences) in the brain and in the skull; finite at the center
pb = Matrix(b.locs[:, [:loc_x, :loc_y, :loc_z]])
pb = 80 .* pb ./ sqrt.(sum(abs2, pb; dims = 2))
rb = nibs_model(m; points = pb).points
@test rb.potential ≈ b.potential && rb.field ≈ b.field && rb.field_radial ≈ b.field_radial
@test all(==(1), rb.shell) && isnothing(r.points)
pt_m(x) = nibs_model(m; points = reshape(x, 1, 3)).points
for x0 in ([10.0, 30, 40], [0.0, 60, 58])
    e_pt = pt_m(x0).field[1, :]
    g0 = [
        -(
            pt_m(x0 .+ 1e-3 .* (1:3 .== i)).potential[1] -
            pt_m(x0 .- 1e-3 .* (1:3 .== i)).potential[1]
        ) / 2e-6 for i = 1:3
    ]
    @test g0 ≈ e_pt rtol = 1e-6
end
@test pt_m([10.0, 30, 40]).shell == [1] && pt_m([0.0, 60, 58]).shell == [3]
pc = nibs_model(m; points = [0 0 0; 0 0 1e-6]).points
@test all(isfinite, pc.field)
@test pc.field[1, :] ≈ pc.field[2, :] rtol = 1e-6
# reciprocity: field of point electrodes (small disks) = I (L_B − L_A), L: lead field of a dipole
# in the 4-shell sphere (_leadfield(), _shell_factors())
g4 = NA._shell_factors(radii, cnd, 400)
for x in ([0.01, 0.03, 0.04], [-0.02, 0.05, 0.04])
    ep = NA._sphere_tes(
        reshape(unitv(x), 1, 3),
        ue,
        [1.0, -1.0],
        [1e-4, 1e-4],
        radii,
        cnd,
        sqrt(sum(abs2, x)) / R,
        400,
    ).e[
        1,
        :,
    ]
    L = NA._leadfield(x, ue, R, cnd[1]; nmax = 400, g = g4)
    @test ep ≈ L[2, :] .- L[1, :] rtol = 1e-6
end
@test_throws ArgumentError nibs_model(m; points = [0 0 93])
@test_throws ArgumentError nibs_model(m; points = [0 0])
@test_throws ArgumentError nibs_model(m; model = :planar, points = [0 0 40])
# more current, more potential (linear)
@test nibs_model(
    nibs_montage(; anode = "F3", cathode = "Fp2", current = 4, width = 50, height = 70),
).potential ≈ 2 .* r.potential
# planar point-source model (arbitrary units)
p = nibs_model(m; model = :planar, plot = true)
@test p.potential[f3] == 2 && p.fig isa GLMakie.Figure && isnothing(p.field)
@test_throws ArgumentError nibs_model(m; model = :planar, plot = true, quantity = :field)
@test_throws ArgumentError nibs_model(m; quantity = :current)
# high-definition 4 × 1 montage
hd = nibs_montage(;
    anode = "C3",
    cathode = ["FC1", "FC5", "CP1", "CP5"],
    current = 2,
    shape = :ellipse,
    width = 12,
    height = 12,
)
@test argmax(nibs_model(hd).potential) == findfirst(==("C3"), r.labels)
@test_throws ArgumentError nibs_model(
    nibs_montage(; anode = "XX", cathode = "Fp2", current = 2),
)
# electrode outside the head circle (TP10), alias of a position of the cap (T3: T7)
@test length(
    nibs_model(nibs_montage(; anode = "F3", cathode = "TP10", current = 2)).labels,
) == 62
@test "T3" in nibs_model(nibs_montage(; anode = "T3", cathode = "O2", current = 2)).labels
@test_throws ArgumentError nibs_model(
    nibs_montage(; anode = "T3", cathode = "T7", current = 2),
)
# TMS: built-in figure-8 coil (magnetic dipoles: moments of a wing = area of its windings)
c8 = nibs_coil(:fig8)
@test c8 isa NA.NIBSCOIL && size(c8.pos) == size(c8.mom)
@test sum(c8.mom[c8.pos[:, 1] .< 0, 3]) ≈ sum(π .* range(0.028, 0.0435; length = 9) .^ 2)
@test sum(c8.mom[:, 3]) ≈ 0 atol = 1e-12
@test_throws ArgumentError nibs_coil(:round)
@test_throws ArgumentError nibs_coil(; r_in = 50, r_out = 40)
# field in the sphere: no radial component, curl E = −∂B/∂t (B of the coil dipoles), div E = 0,
# 0 at the center
cpos = c8.pos .+ [0 0 0.096]
etms(x) = NA._sphere_tms(reshape(x, 1, 3), cpos, c8.mom, 1e6)[1, :]
function btms(x)
    b = zeros(3)
    for k in axes(cpos, 1)
        a = x .- cpos[k, :]
        mk = c8.mom[k, :]
        b .+= 1e-7 .* (3 .* sum(mk .* a) .* a ./ sum(abs2, a)^2.5 .- mk ./ sum(abs2, a)^1.5)
    end
    return b
end
for x in ([0.01, 0.02, 0.06], [-0.03, 0.01, 0.07])
    e_tms = etms(x)
    @test abs(sum(e_tms .* x)) / (sqrt(sum(abs2, x)) * sqrt(sum(abs2, e_tms))) < 1e-10
    J = hcat(
        [
            (etms(x .+ 1e-6 .* (1:3 .== j)) .- etms(x .- 1e-6 .* (1:3 .== j))) ./ 2e-6
            for j = 1:3
        ]...,
    )
    @test [J[3, 2] - J[2, 3], J[1, 3] - J[3, 1], J[2, 1] - J[1, 2]] ≈ -1e6 .* btms(x) rtol =
        1e-6
    @test abs(J[1, 1] + J[2, 2] + J[3, 3]) < 1e-6 * sqrt(sum(abs2, J))
end
@test all(==(0), etms([0.0, 0.0, 0.0]))
# montage: field at the surface of the brain strongest under the coil; under the coil the field
# points away from the handle; independent of the conductivities; linear in dI/dt
mt = nibs_montage(; type = :tms, label = "C3", ydir = "CP5", didt = 100)
rt = nibs_model(mt; depth = 12, plot = true)
@test isnothing(rt.potential) && rt.fig isa GLMakie.Figure
@test 100 < maximum(rt.field_magnitude) < 400 && maximum(abs, rt.field_radial) < 1e-9
@test rt.labels[argmax(rt.field_magnitude)] == "C3"
uc = Vector(rt.locs[findfirst(==("C3"), rt.labels), [:loc_x, :loc_y, :loc_z]])
uh = Vector(rt.locs[findfirst(==("CP5"), rt.labels), [:loc_x, :loc_y, :loc_z]])
uc ./= sqrt(sum(abs2, uc))
uh = uh ./ sqrt(sum(abs2, uh)) .- sum(uh .* uc) / sqrt(sum(abs2, uh)) .* uc
pt_tms = nibs_model(mt; points = reshape(70 .* uc, 1, 3)).points
@test isnothing(pt_tms.potential) && pt_tms.shell == [1]
@test sum(pt_tms.field[1, :] .* uh) / (pt_tms.field_magnitude[1] * sqrt(sum(abs2, uh))) ≈ -1 atol =
    1e-6
@test nibs_model(mt; points = reshape(70 .* uc, 1, 3), conductivity = fill(0.3, 4)).points.field ≈
      pt_tms.field
mt2 = nibs_montage(; type = :tms, label = "C3", ydir = "CP5", didt = 50)
@test nibs_model(mt2; depth = 12).field ≈ rt.field ./ 2
# dI/dt from the intensity (% MSO) and the coil
mt3 = nibs_montage(; type = :tms, label = "C3", ydir = "CP5", didt = NaN, intensity = 50)
@test nibs_model(mt3; depth = 12, coil = nibs_coil(:fig8; didt_max = 100)).field ≈
      rt.field ./ 2
@test_throws ArgumentError nibs_model(mt3)
# default handle direction: backwards
@test nibs_model(nibs_montage(; type = :tms, label = "Cz")).field_magnitude isa
      Vector{Float64}
@test_throws ArgumentError nibs_model(mt; quantity = :potential)
@test_throws ArgumentError nibs_model(mt; quantity = :radial)
@test_throws ArgumentError nibs_model(mt; model = :planar)
@test_throws ArgumentError nibs_model(nibs_montage(; type = :tms, label = ["C3", "C4"]))
@test_throws ArgumentError nibs_model(
    nibs_montage(; type = :tms, label = "C3", ydir = "C3"),
)
# invalid head models
@test_throws ArgumentError nibs_model(m; model = :fem)
@test_throws ArgumentError nibs_model(m; radii = [80, 92], conductivity = [0.3])
@test_throws ArgumentError nibs_model(m; radii = [92, 80], conductivity = [0.3, 0.3])
@test_throws ArgumentError nibs_model(m; depth = 92)

@info "Test: forward(), forward_eeg()"
# MEG + EEG of the MNE sample recording (measurement info), 36 sources, 3-layer BEM (320
# triangles); reference: the forward solution of MNE-Python made from the same files
tf = joinpath(testfiles_path, "mesh")
fwd_ref = import_fwd(joinpath(tf, "mne-test-meg-eeg-fwd.fif"))
src36 = import_src(joinpath(tf, "mne-test-surf-src.fif"))
bem3 = import_bem(joinpath(tf, "sample-320-320-320-bem-sol.fif"))
T_hm = import_trans(joinpath(tf, "sample_audvis_raw-trans.fif"))
fw = forward(joinpath(tf, "mne-test-meg-eeg-info.fif"), src36, bem3, T_hm; mindist = 0)
@test fw.labels == fwd_ref.labels && fw.channel_type == fwd_ref.channel_type
@test fw.orientation === :free && fw.frame === :head && size(fw.gain) == (366, 108)
for ty in ("grad", "mag", "eeg")
    i = findall(==(ty), fw.channel_type)
    @test maximum(abs.(fw.gain[i, :] .- fwd_ref.gain[i, :])) <
          1e-6 * maximum(abs.(fwd_ref.gain[i, :]))
end
@test fw.src.pos ≈ fwd_ref.src.pos atol = 1e-3
@test fw.header[:units][1] == "T/m/Am" && fw.header[:units][end] == "V/Am"
# MEG only, 1-layer BEM (inner skull of the 3-layer model): EEG needs 3 layers
bem1 = NA.BEM(bem3.surfaces[1:1], [0.3])
@test_throws ArgumentError forward(
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    src36,
    bem1,
    T_hm,
)
@test_throws ArgumentError forward(
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    src36,
    bem3,
    T_hm;
    meg = false,
    eeg = false,
)
# EEG from positions (head frame) with the reference electrode of the recording
fs, _, _ = load_fiff(joinpath(tf, "mne-test-meg-eeg-info.fif"); read_data = false)
chs = fs[:meas_info][:ch_info]
ie = [i for i in eachindex(chs) if NA._find_fiff_chtype(chs[i].kind) == "eeg"]
el = DataFrame(:label => fs[:meas_info][:ch_names][ie],
    :x => [1000 * chs[i].loc[1] for i in ie], :y => [1000 * chs[i].loc[2] for i in ie],
    :z => [1000 * chs[i].loc[3] for i in ie])
fe = forward_eeg(el, src36, bem3, T_hm; mindist = 0, ref = 1000 .* chs[ie[1]].loc[4:6])
@test fe.gain ≈ fwd_ref.gain[fwd_ref.channel_type .== "eeg", :] rtol = 1e-6
# without reference: potentials against infinity differ by the potential at the reference
fe0 = forward_eeg(el, src36, bem3, T_hm; mindist = 0)
@test !(fe0.gain ≈ fe.gain)
# sources closer than mindist to the inner skull are omitted
@test size(forward_eeg(el, src36, bem3, T_hm; mindist = 20).src.pos, 1) < 36
@test_throws ArgumentError forward_eeg(
    el,
    src36,
    NA.BEM(bem3.surfaces, bem3.conductivity),
    T_hm,
)
@test_throws ArgumentError forward_eeg(el[:, [:label, :x]], src36, bem3, T_hm)

@info "Test: bem_solve(), bem_decimate(), bem_repair()"
# BEM solution; reference: MNE-Python (make_bem_solution(), float32 in the file), 3 layers with the
# isolated skull approach
bem_ns = bem_solve(NA.BEM(bem3.surfaces, bem3.conductivity))
@test size(bem_ns.solution) == (486, 486) && bem_ns.method === :linear
@test maximum(abs.(bem_ns.solution .- bem3.solution)) < 1e-6 * maximum(abs.(bem3.solution))
@test bem_ns.header[:solver] == "NeuroAnalyzer" && last(bem_ns.history) == "bem_solve(BEM)"
# concentric spheres; reference: analytical solution of the potential of a radial dipole in a
# homogeneous sphere (1 layer, 1280 triangles)
v_ico, f_ico = NA._ico_surface(3)
f_ico, _ = NA._mesh_outward(v_ico, f_ico)
sph(r; f = f_ico, v = v_ico) = NA.SURFACE(v .* r, f; frame = :tkr)
bem_s = bem_solve(NA.BEM([sph(90)], [0.3]))
z_d = 0.05                                      # dipole (m) on the z axis, radial, 1 A·m
rr = v_ico .* 0.09
g_inf = [(rr[i, 3] - z_d) / norm(rr[i, :] .- [0, 0, z_d])^3 for i in axes(rr, 1)]
v_bem = bem_s.solution * (g_inf .* 2 ./ (4π * 0.3))
b_d = z_d / 0.09
v_an = map(eachrow(v_ico)) do u
    # V = Σ (2n + 1) b^(n - 1) P_n(cos θ) / (4π σ R²)
    c, p0, p1, s = u[3], 1.0, u[3], 0.0
    for n = 1:200
        s += (2n + 1) * b_d^(n - 1) * p1
        p0, p1 = p1, ((2n + 1) * c * p1 - n * p0) / (n + 1)
    end
    return s / (4π * 0.3 * 0.09^2)
end
v_bem .-= sum(v_bem) / length(v_bem)
v_an .-= sum(v_an) / length(v_an)
@test cor(v_bem, v_an) > 0.999 && norm(v_bem .- v_an) / norm(v_an) < 0.03
# 1 or 3 layers
@test_throws ArgumentError bem_solve(NA.BEM([sph(80), sph(90)], [0.3, 0.3]))

# decimation: one step back of the subdivision, whatever the order of the vertices and triangles
v_ico2, f_ico2 = NA._ico_surface(2)
rng_bem = Xoshiro(1)
pv, pf = randperm(rng_bem, 642), randperm(rng_bem, 1280)
f_mix = invperm(pv)[f_ico][pf, :]
bem_mix = NA.BEM([sph(80; v = v_ico[pv, :], f = f_mix), sph(90)], [0.3, 0.3])
bem_d = bem_decimate(bem_mix; triangles = 320)
tri_set(v, f) = Set(Set(round.(Int, 1000 .* v[i, :]) for i in t) for t in eachrow(f))
for (s, r) in zip(bem_d.surfaces, (80, 90))
    @test size(s.vertices) == (162, 3) &&
          tri_set(s.vertices, s.faces) == tri_set(v_ico2 .* r, f_ico2)
end
@test size(bem_decimate(bem_mix; triangles = 100).surfaces[1].faces, 1) == 80
@test bem_decimate(bem_mix).surfaces[1].faces == f_mix
@test_throws ArgumentError bem_decimate(bem_mix; triangles = 10)
# not a subdivided mesh: octahedron with one triangle divided into 3
v_oct, f_oct = NA._oct_surface(1)
f_oct, _ = NA._mesh_outward(v_oct, f_oct)
for _ = 1:12
    local t_o = f_oct[1, :]
    global v_oct = [v_oct; 1.1 .* sum(v_oct[t_o, :]; dims = 1) ./ 3]
    local n_o = size(v_oct, 1)
    global f_oct =
        [f_oct[2:end, :]; t_o[1] t_o[2] n_o; t_o[2] t_o[3] n_o; t_o[3] t_o[1] n_o]
end
@test size(f_oct, 1) == 32 && isnothing(NA._mesh_unsubdivide(f_oct, size(v_oct, 1)))
@test_throws ArgumentError bem_decimate(
    NA.BEM([sph(10; v = v_oct, f = f_oct)], [0.3]);
    triangles = 20,
)

# crossing surfaces: the outer skull is cut flat in front, as in an MRI with a part of the head missing
flat(r, y) = (s = sph(r); s.vertices[:, 2] .= min.(s.vertices[:, 2], y); s)
bem_x = NA.BEM([sph(80), flat(85, 74), flat(92, 77)], [0.3, 0.006, 0.3])
@test isempty(NA._bem_crossings(bem_s.surfaces)) &&
      isempty(NA._bem_crossings(bem3.surfaces))
msg_x = NA._bem_crossings(bem_x.surfaces)
@test length(msg_x) == 1 && startswith(msg_x[1], "inner skull crosses outer skull")
@test_throws ArgumentError bem_solve(bem_x)
bem_r = bem_repair(bem_x; mindist = 3)
@test isempty(NA._bem_crossings(bem_r.surfaces))
@test bem_r.surfaces[1].vertices == bem_x.surfaces[1].vertices
for i = 2:3
    local s_o, s_i = bem_r.surfaces[i], bem_r.surfaces[i - 1]
    local g_i = NA._TriGrid(s_i.vertices, s_i.faces)
    local d_r =
        NA._signed_dist(s_o.vertices, axes(s_o.vertices, 1), s_i.vertices, s_i.faces, g_i)[1]
    @test minimum(d_r) > 2.98
end
@test bem_r.header[:repair].moved[1] == 0 && all(>(0), bem_r.header[:repair].moved[2:3])
# only the vertices that were too close are moved
far = findall(v -> v[2] < 60, eachrow(bem_x.surfaces[2].vertices))
@test bem_r.surfaces[2].vertices[far, :] == bem_x.surfaces[2].vertices[far, :]
@test size(bem_solve(bem_r).solution, 1) == 3 * 642
# nothing to repair: the solution is kept
@test bem_repair(bem_ns; mindist = 0.5).solution == bem_ns.solution
@test_throws ArgumentError bem_repair(bem_x; mindist = 0)
# edges crossing the other surface although all vertices are on the right side
t_in = NA.SURFACE(
    [0 0 -0.9; 0.1 0 0.9; -0.1 0.1 0.9; -0.1 -0.1 0.9],
    [1 2 4; 1 3 2; 1 4 3; 2 3 4],
)
v_c = [-1.0 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 1; 1 -1 1; 1 1 1; -1 1 1; 0.02 0.01 0.0]
f_c = [
    1 3 2;
    1 4 3;
    1 2 6;
    1 6 5;
    2 3 7;
    2 7 6;
    3 4 8;
    3 8 7;
    4 1 5;
    4 5 8;
    5 6 9;
    6 7 9;
    7 8 9;
    8 5 9
]
r_c = NA._surface_nested(t_in, NA.SURFACE(v_c, f_c))
@test !r_c.nested
# point inside a mesh with the grid = with the solid angle
p_rnd = 2 .* rand(rng_bem, 2000, 3) .- 1
g_c = NA._TriGrid(v_ico, f_ico)
@test [NA._grid_inside(Tuple(p), v_ico, f_ico, g_c) for p in eachrow(p_rnd)] ==
      NA._inside_surface(p_rnd, NA.SURFACE(v_ico, f_ico))

@info "Test: run_freesurfer(), forward_eeg() and forward() with a head model"
d_fs = mktempdir()
kw_fs = (subject = "s1", subjects_dir = d_fs)
@test_throws ArgumentError run_freesurfer("no_such_file.nii.gz"; kw_fs...)
@test_throws ArgumentError run_freesurfer(""; subject = "bad name", subjects_dir = d_fs)
@test_throws ArgumentError run_freesurfer(""; subject = "-s", subjects_dir = d_fs)
@test_throws ArgumentError run_freesurfer(
    "";
    subject = "s1",
    subjects_dir = joinpath(d_fs, "with space"),
)
@test_throws ArgumentError run_freesurfer(""; kw_fs..., steps = [:skull])
@test_throws ArgumentError run_freesurfer(""; kw_fs..., steps = Symbol[])
@test_throws ArgumentError run_freesurfer(""; kw_fs..., conductivity = [0.3])
@test_throws ArgumentError run_freesurfer(""; kw_fs..., spacing = "5mm")
@test_throws ArgumentError run_freesurfer(""; kw_fs..., freesurfer = d_fs)
@test isempty(readdir(d_fs))
# a running or interrupted reconstruction
mkpath(joinpath(d_fs, "s1", "scripts"))
touch(joinpath(d_fs, "s1", "scripts", "IsRunning.lh+rh"))
@test_throws ArgumentError run_freesurfer(""; kw_fs...)
rm(joinpath(d_fs, "s1", "scripts", "IsRunning.lh+rh"))
# finished subject: only loaded, FreeSurfer is not needed (volume of fsaverage, BEM surfaces of sample)
d_s1 = joinpath(d_fs, "s1")
foreach(d -> mkpath(joinpath(d_s1, d)), ("bem", "mri/transforms"))
cp(
    joinpath(testfiles_path, "mri", "mri-test-mgh.mgz"),
    joinpath(d_s1, "mri", "T1.mgz");
    follow_symlinks = true,
)
write(
    joinpath(d_s1, "mri", "transforms", "talairach.xfm"),
    "MNI Transform File\nTransform_Type = Linear;\nLinear_Transform =\n1 0 0 0\n0 1 0 10\n0 0 1 0;\n",
)
for (n, srf) in zip(("inner_skull", "outer_skull", "outer_skin"), bem3.surfaces)
    export_surf(joinpath(d_s1, "bem", "$n.surf"), srf)
end
hd = run_freesurfer(""; kw_fs..., steps = [:bem], mindist = 0.5)
@test hd.dir == d_s1 && isnothing(hd.src) && isempty(hd.surfaces) && hd.mri.frame === :tkr
@test hd.bem.solution ≈ bem3.solution rtol = 1e-4
@test import_bem(joinpath(d_s1, "bem", "s1-na-bem-sol.fif")).solution ≈ hd.bem.solution rtol =
    1e-6
# landmarks of the average brain moved by the inverse of the transform (y: -10 mm)
lm_fsa = import_landmarks(joinpath(tf, "fsaverage-fiducials.fif"))
T_fsa = hd.mri.header[:vox2ras_tkr] * inv(hd.mri.header[:vox2ras])
for r in eachrow(hd.landmarks)
    q = lm_fsa[findfirst(==(r.label), lm_fsa.label), :]
    @test [r.x, r.y, r.z] ≈ (T_fsa * [q.x, q.y - 10, q.z, 1])[1:3] atol = 1e-6
end
# smaller surfaces and other conductivities
hd = run_freesurfer(
    "";
    kw_fs...,
    steps = [:bem],
    mindist = 0.5,
    triangles = 80,
    conductivity = [0.33, 0.0042, 0.33],
)
@test size(hd.bem.solution) == (126, 126) && hd.bem.conductivity == [0.33, 0.0042, 0.33]

# head model and digitization: coregistration, then the forward solution
hm = (
    bem = bem3,
    src = src36,
    scalp = import_surf(joinpath(tf, "sample-outer_skin.surf"); tkr = true),
    landmarks = import_landmarks(joinpath(tf, "sample-fiducials.fif")),
)
dig_me = import_dig(joinpath(tf, "mne-test-meg-eeg-info.fif"))
T_me = coregister(hm.scalp, hm.landmarks, dig_me)
fh = forward_eeg(dig_me, hm; mindist = 0)
@test fh.labels == filter(l -> startswith(l, "eeg_") && l != "eeg_0", dig_me.label)
@test fh.gain ≈
      forward_eeg(dig_me[in(fh.labels).(dig_me.label), :], src36, bem3, T_me; mindist = 0).gain
fh = forward(joinpath(tf, "mne-test-meg-eeg-info.fif"), hm; mindist = 0)
@test fh.labels == fwd_ref.labels
# close to the solution with the manual coregistration
for ty in ("grad", "mag", "eeg")
    i = findall(==(ty), fh.channel_type)
    @test cor(vec(fh.gain[i, :]), vec(fwd_ref.gain[i, :])) > 0.9
end
@test_throws ArgumentError forward_eeg(
    dig_me,
    (bem = bem3, src = nothing, scalp = hm.scalp, landmarks = hm.landmarks),
)
@test_throws ArgumentError forward_eeg(dig_me[dig_me.kind .!= "eeg", :], hm)

# CTF recording with third-order gradient compensation (271 axial gradiometers, reference sensors);
# reference: MNE-Python; the head is shifted by 50 mm to fit in the helmet
ctf_info = joinpath(tf, "mne-test-ctf-info.fif")
T_ctf = copy(T_hm)
T_ctf[3, 4] += 50
fwd_ctf = import_fwd(joinpath(tf, "mne-test-ctf-fwd.fif"))
fw_ctf = forward(ctf_info, src36, bem3, T_ctf; mindist = 0)
@test fw_ctf.labels == fwd_ctf.labels && size(fw_ctf.gain) == (271, 108)
@test maximum(abs.(fw_ctf.gain .- fwd_ctf.gain)) < 1e-6 * maximum(abs.(fwd_ctf.gain))
# axial gradiometers measure the field difference in T (planar: T/m)
@test all(==("grad"), fw_ctf.channel_type) && fw_ctf.channel_type == fwd_ctf.channel_type
@test all(==("T/Am"), fw_ctf.header[:units]) &&
      fwd_ctf.header[:units] == fw_ctf.header[:units]
# compensation matrices of the file; compensation of selected channels
fs_ctf, fo_ctf, _ = load_fiff(ctf_info; read_data = false)
mi_ctf = fs_ctf[:meas_info]
comps_ctf = NA._fiff_ctf_comps(fo_ctf, mi_ctf)
@test [c.order for c in comps_ctf if c.order <= 3] == [1, 2, 3]
meg_ctf = [
    i for i in eachindex(mi_ctf[:ch_info]) if
    NA._find_fiff_chtype(mi_ctf[:ch_info][i].kind) == "meg"
]
ref_ctf, C_ctf = NA._fwd_compensation(fo_ctf, mi_ctf, meg_ctf[1:5])
@test size(C_ctf) == (5, 5 + length(ref_ctf)) && C_ctf[:, 1:5] == I(5) &&
      any(!iszero, C_ctf[:, 6:end])
@test all(i -> NA._find_fiff_chtype(mi_ctf[:ch_info][i].kind) == "meg_ref", ref_ctf)
# without the matrices or the reference sensors: not compensated; different orders: error
@test isnothing(
    NA._fwd_compensation(
        filter(x -> x[2] != "mne_ctf_comp_data" && x[3] != "mne_ctf_comp_data", fo_ctf),
        mi_ctf,
        meg_ctf,
    ),
)
mi_noref = copy(mi_ctf)
mi_noref[:ch_info] = mi_ctf[:ch_info][meg_ctf]
mi_noref[:ch_names] = mi_ctf[:ch_names][meg_ctf]
@test isnothing(NA._fwd_compensation(fo_ctf, mi_noref, collect(eachindex(meg_ctf))))
mi_mix = copy(mi_ctf)
mi_mix[:ch_info] = [
    i == meg_ctf[1] ? merge(ch, (coil_type = ch.coil_type & 0xFFFF,)) : ch for
    (i, ch) in enumerate(mi_ctf[:ch_info])
]
@test_throws ArgumentError NA._fwd_compensation(fo_ctf, mi_mix, meg_ctf)
# dipole fit in fT: position and moment of a source of the reference
k_ctf = 11
u_ctf = normalize(
    fwd_ctf.src.pos[k_ctf, :] .-
    NA._fit_sphere(NA._apply_transform(inv(T_ctf), bem3.surfaces[1].vertices))[1],
)
q_ctf = cross(u_ctf, [1.0, 0.0, 0.0]) .* 20
dp_ctf = dipole_fit(
    reshape(fwd_ctf.gain[:, (3k_ctf - 2):(3k_ctf)] * q_ctf .* 1e6, :, 1),
    ctf_info,
    bem3,
    T_ctf;
    ch = fwd_ctf.labels,
)
@test norm(dp_ctf.pos[1, :] .- fwd_ctf.src.pos[k_ctf, :]) < 0.2 && dp_ctf.gof[1] > 0.9999
@test dp_ctf.q[:, 1] ≈ q_ctf rtol = 0.05
# inverse operator: noise covariance in fT², the currents of the source estimate in A·m (the same
# with the lead field labelled as magnetometers, also in T)
nc_ctf = NA.NOISECOV(
    Matrix(100.0I, 271, 271),
    fwd_ctf.labels,
    fwd_ctf.channel_type;
    units = fill("fT", 271),
    nfree = 1000,
)
fwd_mag = deepcopy(fwd_ctf)
fwd_mag.channel_type .= "mag"
fwd_mag.header[:units] = fill("T/Am", 271)
@test inverse_operator(fwd_ctf, nc_ctf).source_cov ≈
      inverse_operator(fwd_mag, nc_ctf).source_cov
# noise covariance in the units of the channels: saved in SI units and read back
f_ctf_cov = joinpath(mktempdir(), "na-ctf-cov.fif")
export_cov(f_ctf_cov, nc_ctf)
nc_ctf2 = import_cov(f_ctf_cov; info = ctf_info)
@test all(==("fT"), nc_ctf2.units) && nc_ctf2.cov ≈ nc_ctf.cov

@info "Test: dipole_fit() (BEM)"
# simulated dipole (MRI frame, not on the grid) in the 3-layer BEM of the sample subject
model = NA._fwd_model_fiff(joinpath(tf, "mne-test-meg-eeg-info.fif"), bem3, T_hm)
na = [NA._FWD_TO_NA[u] for u in model.units]
x_mri = [23.7, -12.3, 41.9]
x_head = vec(NA._apply_transform(inv(T_hm), reshape(x_mri, 1, 3)))
# moment tangential to the inner skull (MEG: the radial component is omitted from the fit, as
# in MNE-Python, so only tangential dipoles are recovered exactly)
c_is = NA._fit_sphere(NA._apply_transform(inv(T_hm), bem3.surfaces[1].vertices))[1]
r_hat = normalize(x_head .- c_is)
q_true = [20e-9, -10e-9, 15e-9]
q_true = q_true .- dot(q_true, r_hat) .* r_hat
G_sim = NA._fwd_gain(model, reshape(x_mri ./ 1000, 1, 3)) .* na
d_sim = G_sim * q_true
for ty in ("grad", "eeg")
    local sel, dp
    sel = model.types .== ty
    dp = dipole_fit(
        reshape(d_sim[sel], :, 1),
        joinpath(tf, "mne-test-meg-eeg-info.fif"),
        bem3,
        T_hm;
        ch = model.labels[sel],
    )
    @test dp.frame === :head && dp.gof[1] > 0.9999
    @test norm(dp.pos[1, :] .- x_head) < 0.2
    @test dp.q[:, 1] ≈ q_true .* 1e9 rtol = 0.02
end
# EEG: radial moments are recovered as well
q_rad = 20e-9 .* r_hat
sel = model.types .== "eeg"
dp = dipole_fit(
    reshape(G_sim[sel, :] * q_rad, :, 1),
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels[sel],
)
@test norm(dp.pos[1, :] .- x_head) < 0.05
@test dp.q[:, 1] ≈ q_rad .* 1e9 rtol = 1e-3
# EEG electrodes given as positions (no reference: average-referenced data)
ie_m = findall(==("eeg"), model.types)
el_m = el[[findfirst(==(l), el.label) for l in model.labels[ie_m]], :]
m_el = NA._fwd_model_eeg(Matrix(el_m[:, [:x, :y, :z]]), String.(el_m.label), bem3, T_hm)
d_el = (NA._fwd_gain(m_el, reshape(x_mri ./ 1000, 1, 3)) .* 1e6) * q_true
dp = dipole_fit(reshape(d_el, :, 1), el_m, bem3, T_hm)
@test norm(dp.pos[1, :] .- x_head) < 0.05
@test dp.q[:, 1] ≈ q_true .* 1e9 rtol = 1e-3
# MEG + EEG: noise covariance needed (whitening); moving dipole
nsd = [t == "eeg" ? 0.2 : t == "mag" ? 20.0 : 4.0 for t in model.types]
nc_sim = NA.NOISECOV(Matrix(Diagonal(nsd .^ 2)), model.labels, model.types; nfree = 1000)
@test_throws ArgumentError dipole_fit(
    d_sim[:, :],
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels,
)
dp = dipole_fit(
    d_sim * ones(1, 2),
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels,
    noise = nc_sim,
    mode = :moving,
)
@test size(dp.pos) == (2, 3) && all(i -> norm(dp.pos[i, :] .- x_head) < 0.2, 1:2) &&
      all(>(0.999), dp.gof)
@test occursin("frame: head", repr(MIME("text/plain"), dp))
# projector (e.g. SSP): an interference pattern added to the data is removed by projection
sel = model.types .== "grad"
u = normalize(sin.(1:count(sel)))
P = Matrix(1.0I, count(sel), count(sel)) .- u * u'
d_int = d_sim[sel] .+ 50 .* u
dp = dipole_fit(
    reshape(d_int, :, 1),
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels[sel],
    proj = P,
)
@test norm(dp.pos[1, :] .- x_head) < 0.2 && dp.gof[1] > 0.9999 && dp.header[:projected]
dp0 = dipole_fit(
    reshape(d_int, :, 1),
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels[sel],
)
@test dp0.gof[1] < dp.gof[1]
@test_throws ArgumentError dipole_fit(
    reshape(d_int, :, 1),
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels[sel],
    proj = P[1:5, 1:5],
)
@test_throws ArgumentError dipole_fit(
    d_sim[1:5, :],
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = model.labels,
)
@test_throws ArgumentError dipole_fit(
    reshape(d_sim[1:10], :, 1),
    joinpath(tf, "mne-test-meg-eeg-info.fif"),
    bem3,
    T_hm;
    ch = ["X$i" for i = 1:10],
)
@test_throws ArgumentError dipole_fit(
    reshape(d_el, :, 1),
    el_m,
    bem3,
    T_hm;
    mode = :rotating,
)

@info "Test: noise_cov()"
eeg_nc = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
e_nc = epoch(eeg_nc; ep_len = 2)
keep_epoch!(e_nc; ep = 1:30)
ch_nc = get_channel(e_nc; type = "eeg")
x_nc = reduce(
    vcat,
    [permutedims(e_nc.data[get_channel(e_nc; ch = ch_nc), 1:256, ep]) for ep = 1:30],
)
x_nc .-= sum(x_nc; dims = 1) ./ size(x_nc, 1)
c = noise_cov(e_nc; ch = ch_nc, seg = (0, 255 / 256))
@test c isa NA.NOISECOV && c.nfree == 7679 && c.labels == ch_nc &&
      c.cov ≈ (x_nc' * x_nc) ./ 7680
@test c.method === :empirical && c.header[:n_samples] == 7680
@test c.shrinkage == 0 && all(==("eeg"), c.channel_type)
# Ledoit-Wolf (reference: scikit-learn ledoit_wolf on the same samples)
c = noise_cov(e_nc; ch = ch_nc, seg = (0, 255 / 256), method = :ledoit_wolf)
@test c.shrinkage ≈ 0.00012017217816975952 rtol = 1e-6
cr = noise_cov(e_nc; ch = ch_nc, reg = 0.1)
ce = noise_cov(e_nc; ch = ch_nc)
@test cr.cov[1, 1] - ce.cov[1, 1] ≈ 0.1 * sum(NA.LinearAlgebra.diag(ce.cov)) / length(ch_nc)
@test cr.cov[1, 2] == ce.cov[1, 2]
@test_throws ArgumentError noise_cov(e_nc; ch = ch_nc, method = :oas)
@test_throws ArgumentError noise_cov(e_nc; ch = ch_nc, seg = (5, 6))
@test c.header[:sss] == false

@info "Test: whitener()"
# validated against mne.cov.compute_whitener (MNE 1.13) on sample_audvis-cov.fif (364 channels,
# 3 SSP projectors, EEG average reference): rank 360 (MEG 302, EEG 58), W'W within 5e-11
rng_w = Random.Xoshiro(2)
lab_w = ["E1", "E2", "E3", "E4", "M1", "M2", "G1", "G2", "G3"]
typ_w = [fill("eeg", 4); fill("mag", 2); fill("grad", 3)]
A_w = randn(rng_w, 9, 9)
cov_w = A_w * A_w' + I
nc_w = NA.NOISECOV(cov_w, lab_w, typ_w)
blk = [1:4, 5:9]
wt = whitener(nc_w)
@test wt.rank == Dict("eeg" => 4, "meg" => 5) && size(wt.W) == (9, 9) && wt.labels == lab_w
@test wt.group == [fill("eeg", 4); fill("meg", 5)]
# whitened covariance: identity within the groups (covariance between groups ignored)
for (g, b) in zip(("eeg", "meg"), blk)
    local r = wt.group .== g
    @test wt.W[r, b] * cov_w[b, b] * wt.W[r, b]' ≈ I
    @test all(==(0), wt.W[r, setdiff(1:9, b)])
end
# magnetometers and gradiometers separately
wt = whitener(nc_w; combine_meg = false)
@test wt.rank == Dict("eeg" => 4, "mag" => 2, "grad" => 3)
# average reference of the EEG: rank 3, whitened projected covariance = I
wt = whitener(nc_w; avg_ref = true, ch = lab_w[1:4])
P_w = I - ones(4, 4) ./ 4
@test wt.rank == Dict("eeg" => 3) && size(wt.W) == (3, 4)
@test wt.W * cov_w[1:4, 1:4] * wt.W' ≈ I(3) && maximum(abs, wt.W * ones(4)) < 1e-10
# projector (e.g. SSP) of the MEG channels; channel order of ch
u_w = normalize([1.0, 2, 0, 1, -1])
P_m = I - u_w * u_w'
ch_m = lab_w[[7, 5, 8, 6, 9]]
wt = whitener(nc_w; ch = ch_m, proj = P_m)
im_w = [findfirst(==(l), lab_w) for l in ch_m]
@test wt.rank == Dict("meg" => 4) && wt.W * (P_m * cov_w[im_w, im_w] * P_m') * wt.W' ≈ I(4)
@test maximum(abs, wt.W * u_w) < 1e-10
# projector mixing mag and grad: whitened together even with combine_meg = false
@test whitener(nc_w; ch = ch_m, proj = P_m, combine_meg = false).rank == Dict("meg" => 4)
# given rank; Maxwell-filtered data: MEG rank at most the number of SSS components
@test whitener(nc_w; rank = Dict("meg" => 3)).rank == Dict("eeg" => 4, "meg" => 3)
nc_w.header[:sss] = true
nc_w.header[:sss_rank] = 2
@test whitener(nc_w; combine_meg = false).rank == Dict("eeg" => 4, "meg" => 2)
@test_throws ArgumentError whitener(nc_w; ch = ["E1", "X1"])
@test_throws ArgumentError whitener(nc_w; proj = I(3))
@test_throws ArgumentError whitener(nc_w; rank = Dict("seeg" => 2))
@test_throws ArgumentError whitener(nc_w; rank = Dict("eeg" => 5))

@info "Test: inverse_operator(), apply_inverse()"
# reference: make_inverse_operator() and apply_inverse() of MNE-Python 1.13 (λ = 1/9, nave = 10)
# on the test forward solution, 60 channels (NEURO-testing-data/FORMATS/FIF/inverse); also
# validated on the MNE sample data (oct-6 MEG + EEG, volume; MNE within 1e-14, dSPM within 3e-8)
tm = testfiles_path
ref_inv = NA.JSON.parsefile(joinpath(tm, "mesh", "mne-test-inv-reference.json"))
ch_inv = String.(ref_inv["names"])
fwd_inv = import_fwd(joinpath(tm, "mesh", "mne-test-meg-eeg-fwd.fif"))
nc_inv = import_cov(joinpath(tm, "mesh", "mne-test-60ch-cov.fif"))
P_inv = import_inv(joinpath(tm, "mesh", "mne-test-loose-inv.fif")).header[:proj]
ty_inv = fwd_inv.channel_type[[findfirst(==(l), fwd_inv.labels) for l in ch_inv]]
d_inv =
    permutedims(reduce(hcat, [Float64.(r) for r in ref_inv["data"]])) .*
    [Dict("eeg" => 1e6, "mag" => 1e15, "grad" => 1e13)[t] for t in ty_inv]
t_inv = ref_inv["tmin"] .+ (0:4) ./ ref_inv["sfreq"]
for (kind, kw) in (
    ("loose", (loose = 0.2,)),
    ("free", (loose = 1.0,)),
    ("fixed", (fixed = true,)),
    ("nodepth", (loose = 0.2, depth = 0)),
)
    local r
    r = ref_inv["inv"][kind]
    for iop in (
        import_inv(joinpath(tm, "mesh", "mne-test-$kind-inv.fif")),
        inverse_operator(fwd_inv, nc_inv; ch = ch_inv, proj = P_inv, kw...),
    )
        @test iop.sing[1:3] ≈ Float64.(r["sing"]) rtol = 1e-5
        @test sum(iop.source_cov) ≈ r["source_cov_sum"] rtol = 1e-5
        for (key, v) in r["stc"]
            local m, o, stc
            m, o = split(key, "-")
            stc = NA._apply_inverse(
                iop,
                d_inv,
                t_inv;
                method = Symbol(lowercase(m)),
                pick_ori = o == "None" ? nothing : Symbol(o),
                nave = 10,
            )
            o == "vector" || @test stc.data[11, 1, :] ≈ Float64.(v["src11"]) rtol = 1e-5
            @test sum(abs, stc.data) ≈ v["abs_sum"] rtol = 1e-5
        end
    end
end
iop = inverse_operator(fwd_inv, nc_inv; ch = ch_inv, proj = P_inv)
@test iop.orientation === :free && iop.loose == 0.2 && iop.depth == 0.8 &&
      length(iop.sing) == 58
@test iop.header[:noise_rank] == Dict("meg" => 39, "eeg" => 19)
stc = NA._apply_inverse(iop, d_inv, t_inv; method = :mne)
@test stc.measure === :amplitude && stc.units == "A·m" && size(stc.data) == (36, 1, 5)
stc = NA._apply_inverse(iop, d_inv, t_inv; pick_ori = :vector)
@test stc.measure === :dspm && size(stc.data) == (36, 3, 5)
# dSPM scales with √nave, MNE does not depend on it
@test NA._apply_inverse(iop, d_inv, t_inv; nave = 4).data ≈
      2 .* NA._apply_inverse(iop, d_inv, t_inv; nave = 1).data
@test NA._apply_inverse(iop, d_inv, t_inv; method = :mne, nave = 4).data ≈
      NA._apply_inverse(iop, d_inv, t_inv; method = :mne, nave = 1).data
# NEURO object: channels by label; averaged data: nave = number of epochs
obj_inv = create_object(; data_type = "meg")
create_data!(
    obj_inv;
    data = cat(d_inv, zeros(60, 5, 10); dims = 3),
    fs = 1000,
    type = "mag",
)
obj_inv.header.recording[:label] = ch_inv[[41:60; 1:40]]
obj_inv.data = obj_inv.data[[41:60; 1:40], :, :]
obj_inv.header.recording[:data_type] = "avg"
stc = apply_inverse(iop, obj_inv)
@test stc.data ≈ NA._apply_inverse(iop, d_inv, t_inv; nave = 10).data
@test stc.time == obj_inv.epoch_time && stc.header[:nave] == 10 && length(stc.history) == 1
# printed text of info(x)
function info_text(x; kwargs...)
    file = tempname()
    open(io -> redirect_stdout(() -> info(x; kwargs...), io), file, "w")
    return read(file, String)
end
v, k = findmax(abs, stc.data[:, 1, :])
@test occursin("at $(NA._info_r(stc.time[k[2]])) s, source $(k[1]) ", info_text(stc))
@test occursin("nave: 10", info_text(stc))
@test occursin("singular values: ", info_text(iop))
@test occursin("noise SD (eeg): median", info_text(nc_inv))
@test occursin("channels: 366", info_text(fwd_inv)) &&
      occursin("lh (surface)", info_text(src36))
@test occursin("extent of layer 3 [mm]", info_text(bem3))
@test occursin("extent [mm]: x ", info_text(bem3.surfaces[1]))
@test occursin("moment: [1.0, 2.0, 2.0]", info_text(NA.DIPOLE((0, 0, 0), (1, 2, 2))))
mri_i = NA.MRI(
    reshape(collect(1.0:24), 2, 3, 4);
    affine = [-2 0 0 5; 0 0 3 5; 0 2 0 5; 0 0 0 1], frame = :ras,
)
out = info_text(mri_i)
@test occursin("orientation: LSA", out) && occursin("field of view: 4 × 6 × 12 mm", out)
@test occursin("values: 1 – 24", out)
@test apply_inverse(iop, obj_inv; ep = 2, method = :mne).data == zeros(36, 1, 5)
# the average without its epochs: number of averaged epochs from the header
obj_inv1 = keep_epoch(obj_inv; ep = 1)
obj_inv1.header.recording[:nave] = 10
@test apply_inverse(iop, obj_inv1).data ≈ stc.data
# several epochs (one kernel), time windows
stcs = apply_inverse(iop, obj_inv; ep = :all, λ = 1)
@test stcs isa Vector{NA.SOURCEESTIMATE} && length(stcs) == 11
@test stcs[1].data ≈ NA._apply_inverse(iop, d_inv, t_inv; λ = 1, nave = 10).data
@test stcs[1].header[:nave] == 10 && stcs[2].header[:nave] == 1 &&
      stcs[3].header[:epoch] == 3
@test occursin("ep = 3", stcs[3].history[end])
stcs = apply_inverse(iop, obj_inv; ep = 1:2, method = :mne, nave = 1)
@test length(stcs) == 2 && stcs[2].data == zeros(36, 1, 5)
@test length(apply_inverse(iop, obj_inv; ep = [1])) == 1
te = obj_inv.epoch_time
stc_w = apply_inverse(iop, obj_inv; seg = (te[2], te[4]))
@test stc_w.time == te[2:4] && stc_w.data ≈ stc.data[:, :, 2:4]
@test_throws ArgumentError apply_inverse(iop, obj_inv; ep = :first)
@test_throws ArgumentError apply_inverse(iop, obj_inv; ep = Int64[])
@test_throws ArgumentError apply_inverse(iop, obj_inv; ep = 20)
@test_throws ArgumentError apply_inverse(iop, obj_inv; seg = (te[3], te[2]))
@test_throws ArgumentError apply_inverse(iop, obj_inv; seg = (10, 11))
@test_throws ArgumentError apply_inverse(iop, obj_inv; nave = 0)
@test_throws ArgumentError apply_inverse(iop, keep_channel(obj_inv; ch = ch_inv[1:30]))
@test_throws ArgumentError NA._apply_inverse(iop, d_inv, t_inv; method = :lcmv)
# eLORETA: reference apply_inverse(method = "eLORETA", method_params = dict(max_iter = 100)) of
# MNE-Python 1.13 (λ = 1/9, nave = 10); all orientations, force_equal: within 1.2e-6
for (kind, kw, fe, o, src11, total) in (
    (
        "loose",
        (loose = 0.2,),
        false,
        nothing,
        [
            2.3793109856077833e-10,
            3.6324917253135844e-9,
            6.105909759519658e-9,
            3.5070860062654995e-9,
            1.462350700143442e-10,
        ],
        1.0167965263506883e-7,
    ),
    (
        "loose",
        (loose = 0.2,),
        true,
        nothing,
        [
            1.6393242338645633e-10,
            3.6521818516303063e-9,
            6.301450272090639e-9,
            3.6054404070435947e-9,
            1.5264186802713335e-10,
        ],
        1.0405047181685215e-7,
    ),
    (
        "fixed",
        (fixed = true,),
        false,
        nothing,
        [
            -3.510919440171308e-10,
            4.079293175257826e-9,
            7.717538164214607e-9,
            4.221868013396011e-9,
            1.8562286946758123e-10,
        ],
        1.1875136322253025e-7,
    ),
    (
        "loose",
        (loose = 0.2,),
        false,
        :normal,
        [
            -1.3690542557576695e-11,
            3.624021758108796e-9,
            6.074082961826876e-9,
            3.5012972224752887e-9,
            1.1728458900194218e-10,
        ],
        8.172658550743216e-8,
    ),
    (
        "free",
        (loose = 1.0,),
        false,
        :vector,
        [2.2646880873206203e-10, -4.694405028667935e-11, -1.8949207318826477e-10],
        1.6847838257605328e-7,
    ))
    for iop_e in (
        import_inv(joinpath(tm, "mesh", "mne-test-$kind-inv.fif")),
        inverse_operator(fwd_inv, nc_inv; ch = ch_inv, proj = P_inv, kw...),
    )
        stc_e = NA._apply_inverse(
            iop_e,
            d_inv,
            t_inv;
            method = :eloreta,
            pick_ori = o,
            nave = 10,
            force_equal = fe,
            eloreta_iter = 100,
        )
        @test (o === :vector ? stc_e.data[11, :, 1] : stc_e.data[11, 1, :]) ≈ src11 rtol =
            1e-5
        @test sum(abs, stc_e.data) ≈ total rtol = 1e-5
        @test stc_e.measure === :eloreta && stc_e.units == "A·m"
    end
end
# weights cached per λ; the estimate does not depend on nave; not converged: warning
iop_e = import_inv(joinpath(tm, "mesh", "mne-test-loose-inv.fif"))
a_e = NA._apply_inverse(iop_e, d_inv, t_inv; method = :eloreta, nave = 1).data
@test length(iop_e.header[:eloreta]) == 1
@test NA._apply_inverse(iop_e, d_inv, t_inv; method = :eloreta, nave = 10).data ≈ a_e
@test length(iop_e.header[:eloreta]) == 1
@test NA._apply_inverse(iop_e, d_inv, t_inv; method = :eloreta, eloreta_iter = 1) isa
      NA.SOURCEESTIMATE
@test_throws ArgumentError NA._apply_inverse(
    iop_e,
    d_inv,
    t_inv;
    method = :eloreta,
    eloreta_iter = 0,
)
@test_throws ArgumentError NA._apply_inverse(
    iop_e,
    d_inv,
    t_inv;
    method = :eloreta,
    eloreta_eps = 0,
)
@test occursin(
    "force_equal = false",
    apply_inverse(iop, obj_inv; method = :eloreta).history[end],
)
@test_throws ArgumentError NA._apply_inverse(iop, d_inv[1:10, :], t_inv)
@test_throws ArgumentError NA._apply_inverse(
    import_inv(joinpath(tm, "mesh", "mne-test-fixed-inv.fif")),
    d_inv,
    t_inv;
    pick_ori = :normal,
)
@test_throws ArgumentError inverse_operator(fwd_inv, nc_inv; ch = ["MEG 0111", "X"])
@test_throws ArgumentError inverse_operator(fwd_inv, nc_inv; ch = ch_inv, loose = 1.5)

@info "Test: dipole_fit()"
# synthetic 64-channel cap on a 90 mm sphere centered at (0, 0, 10) mm
rng = Random.Xoshiro(1)
n = 64
pts = Vector{Float64}[]
while length(pts) < n
    local v = randn(rng, 3)
    v ./= norm(v)
    v[3] > -0.3 && push!(pts, v)
end
Rmm = 90.0
ctr = [0.0, 0.0, 10.0]
locs = DataFrame(;
    loc_x = [Rmm * v[1] + ctr[1] for v in pts],
    loc_y = [Rmm * v[2] + ctr[2] for v in pts],
    loc_z = [Rmm * v[3] + ctr[3] for v in pts],
)
U = reduce(vcat, [v' for v in pts])
R = Rmm * 1e-3
σ = 0.33
# dipole at the center, radial moment: V = 3 q cosθ / (4πσR²)
V = NA._leadfield([0.0, 0.0, 0.0], U, R, σ) * [0.0, 0.0, 1.0]
@test maximum(abs.(V .- 3 .* U[:, 3] ./ (4π * σ * R^2))) < 1e-8
# dipoles at any position: gradient of the closed-form potential of a current source at `y` in a
# homogeneous sphere, at the point `x` of its surface
v_src(x, y) =
    (2 / norm(x .- y) + log(2 * R^2 / (R^2 - dot(x, y) + R * norm(x .- y))) / R) / (4π * σ)
for ecc in (0.1, 0.5, 0.9)
    local y = ecc * R .* normalize(randn(Random.Xoshiro(2), 3))
    local h = [1e-6 .* (1:3 .== j) for j = 1:3]
    local L = [
        (v_src(R .* U[i, :], y .+ h[j]) - v_src(R .* U[i, :], y .- h[j])) / 2e-6 for
        i = 1:n, j = 1:3
    ]
    @test NA._leadfield(y, U, R, σ) ≈ L rtol = 1e-6
end
# recover an off-center dipole (fixed mode) from noisy data
x_true = [0.02, -0.015, 0.03] # m
qt = [1.0, 0.5, -0.8]
H = NA._avgref(n)
wave = sin.(2π .* 10 .* (0:0.01:0.1))'
S = (H * NA._leadfield(x_true, U, R, σ) * qt) * wave
S .+= 0.01 * maximum(abs.(S)) .* randn(rng, size(S))
d = dipole_fit(S, locs; σ = σ)
@test d isa NA.DIPOLE
@test size(d.pos) == (1, 3) && size(d.q) == (3, length(wave))
# position error < 2 mm, goodness of fit close to 1
@test norm(vec(d.pos) .- (x_true .* 1e3 .+ ctr)) < 2
@test d.gof[1] > 0.99
@test d.sphere_radius ≈ Rmm atol = 1e-6
@test_throws ArgumentError dipole_fit(S[1:4, :], locs[1:4, :])
# head with a skull (4-shell sphere, default): exact position and moment (tangential, radial);
# the homogeneous sphere puts the dipole too deep, with a goodness of fit close to 1
σ4, r4 = [0.275, 1.654, 0.01, 0.465], [80, 82, 87, 92]
g4h = NA._shell_factors(r4, σ4, 300)
for ecc in (0.3, 0.7, 0.8), q in ([1.0, 0.0, 0.0], [0.3, 0.0, 1.0])
    local x = [0.0, 0.0, ecc * R]
    local s = reshape(NA._leadfield(x, U, R, σ4[1]; nmax = 300, g = g4h) * q, :, 1)
    local d4 = dipole_fit(s, locs)
    @test vec(d4.pos) ≈ x .* 1e3 .+ ctr atol = 0.05
    @test vec(d4.q) ≈ q rtol = 0.01
    @test d4.gof[1] > 0.99999
    local d1 = dipole_fit(s, locs; σ = 0.33)
    @test 0.55 < norm(vec(d1.pos) .- ctr) / (ecc * Rmm) < 0.75 && d1.gof[1] > 0.99
end
# equal conductivities: same as the homogeneous sphere; the unit of the radii does not matter
d1 = dipole_fit(S, locs; σ = fill(σ, 4))
@test d1.pos ≈ d.pos atol = 0.01
@test dipole_fit(S, locs; radii = r4 ./ 1000).pos ≈ dipole_fit(S, locs).pos atol = 0.01
# the dipole stays in the innermost shell
s = reshape(NA._leadfield([0.0, 0.0, 0.93 * R], U, R, σ) * qt, :, 1)
@test norm(vec(dipole_fit(s, locs).pos) .- ctr) <= 0.951 * 80 / 92 * Rmm
@test_throws ArgumentError dipole_fit(S, locs; σ = 0)
@test_throws ArgumentError dipole_fit(S, locs; σ = [0.33, 0.01, 0.33])
@test_throws ArgumentError dipole_fit(S, locs; σ = [0.33, 0.0, 0.01, 0.33])
@test_throws ArgumentError dipole_fit(S, locs; radii = [92, 87, 82, 80])
@test_throws ArgumentError dipole_fit(S, locs; radii = [-80, 82, 87, 92])
@test_throws ArgumentError dipole_fit(S, locs; σ = Float64[], radii = Float64[])

@info "Test: dipole fit helpers"
# least-squares sphere through the electrodes: the cap's center and radius
c_fit, r_fit = NA._fit_sphere(Matrix(locs[!, [:loc_x, :loc_y, :loc_z]]))
@test c_fit ≈ ctr atol = 1e-8
@test r_fit ≈ Rmm
# relative residual of the fit: ≈ 0 at the true position (noise only), larger elsewhere, soft wall outside
D = H * S
c_true = NA._dipole_cost(x_true, U, R, σ, H, D, 0.95)
@test c_true < 1e-3
@test NA._dipole_cost([-0.03, 0.02, 0.0], U, R, σ, H, D, 0.95) > 10 * c_true
@test NA._dipole_cost([0.0, 0.0, 0.099], U, R, σ, H, D, 0.95) > 1.0

@info "Test: BEM and dipole helpers"
let rng = Xoshiro(1), p = [0.01, -0.02, 0.03]
    # potential and field of dipoles vs Matrix formulas
    rr, R = randn(rng, 7, 3), Matrix(qr(randn(rng, 3, 3)).Q)
    G = zeros(7, 4)
    NA._dipole_potential!(G, 1, rr, Tuple(p), R)
    d = rr .- p'
    @test G[:, 2:4] ≈ (d * R) ./ sqrt.(sum(abs2, d; dims = 2)) .^ 3 && all(iszero, G[:, 1])
    nn, ws, bins = randn(rng, 7, 3), rand(rng, 7), [1, 1, 2, 2, 2, 3, 3]
    G = zeros(3, 3)
    NA._dipole_field!(G, 0, (rmag = rr, cosmag = nn, ws = ws, bins = bins), Tuple(p))
    F = [cross(d[i, :], nn[i, :]) .* ws[i] ./ norm(d[i, :])^3 for i = 1:7]
    @test G ≈ [sum(F[bins .== b])[o] for b = 1:3, o = 1:3]
    # reduced data give the same residual variance
    D, L = randn(rng, 10, 200), randn(rng, 10, 3)
    Dr = NA._reduce_data(D)
    @test size(Dr) == (10, 10) && Dr * Dr' ≈ D * D'
    ref = sum(abs2, D .- L * (L \ D)) / sum(abs2, D)
    @test NA._residual_var(NA._orth!(copy(L)), D) ≈ ref
    @test NA._residual_var(NA._orth!(copy(L)), Dr) ≈ ref
    @test NA._dip_resid(NA._dip_basis!(copy(L)), Dr) ≈ NA._dip_lsq(L, D)[2]
    # the best of several starting positions
    x, fx = NA._best_start(v -> sum(abs2, v .- p), [zeros(3), ones(3)], NA.Optim.Options())
    @test norm(x .- p) < 1e-3 && fx < 1e-6
end

true
