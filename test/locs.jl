using DataFrames

# location values are stored exactly (no rounding); reference values have 2 decimals
_approx₂(a::AbstractString, b::AbstractString) = a == b
_approx₂(a, b) = isapprox(a, b; atol = 0.01)
≈₂(a, b) = all(map(_approx₂, Tuple(a), Tuple(b)))

@info "Initializing"
eeg = import_edf(joinpath(testfiles_path, "eeg", "eeg-test-edf.edf"))
locs = import_locs(joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"))

@info "Test: add_locs()"
eeg_tmp = add_locs(eeg; locs = locs)
@test nrow(eeg_tmp.locs) == 23
add_locs!(eeg; locs = locs)
@test nrow(eeg.locs) == 23

@info "Test: info(obj, :locs; ch)"
# location of a channel (rounded)
function loc1(obj, ch)
    l = info(obj, :locs; ch, df = true)
    @test nrow(l) == 1
    return (; label = l.label[1],
        (c => round(l[1, c]; digits = 2) for c in propertynames(l) if c !== :label)...)
end
@test nrow(info(eeg, :locs; ch = ["Fp1", "Fp2"], df = true)) == 2
@test_throws ArgumentError info(eeg, :locs; ch = "xyz")
@test loc1(eeg, "Fp1") == (
    label = "Fp1",
    loc_radius = 0.51,
    loc_theta = 108.0,
    loc_x = -0.31,
    loc_y = 0.95,
    loc_z = -0.03,
    loc_radius_sph = 1.0,
    loc_theta_sph = 108.0,
    loc_phi_sph = -2.0,
)

@info "Test: cart2pol()"
@test cart2pol(1.0, 1.0)≈₂(1.41, 45.0)

@info "Test: pol2cart()"
@test pol2cart(1.41, 45.0)≈₂(1, 1)

@info "Test: sph2cart()"
@test sph2cart(1.73, 45.0, 35.27)≈₂(1.0, 1.0, 1.0)

@info "Test: cart2sph()"
@test cart2sph(1.0, 1.0, 1.0)≈₂(1.73, 45.0, 35.26)

@info "Test: sph2pol()"
# azimuthal equidistant projection: radius × (90 - elevation) / 90
@test sph2pol(1.73, 45.0, 35.26)≈₂(1.05, 45.0)
# below the equator: outside the head outline (radius > 1)
@test sph2pol(1.0, 0.0, -22.5)[1] ≈ 1.25

@info "Test: edit(locs, :convert; from = :sph, to = :cart)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_theta_sph] = 0
locs_tmp = edit(locs_tmp, :convert; from = :sph, to = :cart)
@test locs_tmp[1, :loc_x]≈₂1.0

@info "Test: edit!(locs, :convert; from = :sph, to = :cart)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_theta_sph] = 0
edit!(locs_tmp, :convert; from = :sph, to = :cart)
@test locs_tmp[1, :loc_x]≈₂1.0

@info "Test: edit(locs, :convert; from = :cart, to = :sph)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_x] = 1
locs_tmp[1, :loc_y] = 0
locs_tmp = edit(locs_tmp, :convert; from = :cart, to = :sph)
@test locs_tmp[1, :loc_theta_sph] == 0.0

@info "Test: edit!(locs, :convert; from = :cart, to = :sph)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_x] = 1
locs_tmp[1, :loc_y] = 0
edit!(locs_tmp, :convert; from = :cart, to = :sph)
@test locs_tmp[1, :loc_theta_sph] == 0.0

@info "Test: edit(locs, :convert; from = :cart, to = :pol)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_x] = 1
locs_tmp[1, :loc_y] = 0
locs_tmp = edit(locs_tmp, :convert; from = :cart, to = :pol)
@test locs_tmp[1, :loc_theta] == 0.0

@info "Test: edit!(locs, :convert; from = :cart, to = :pol)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_x] = 1
locs_tmp[1, :loc_y] = 0
edit!(locs_tmp, :convert; from = :cart, to = :pol)
@test locs_tmp[1, :loc_theta] == 0.0

@info "Test: edit(locs, :convert; from = :sph, to = :pol)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_theta_sph] = 0
locs_tmp[1, :loc_phi_sph] = 0
locs_tmp = edit(locs_tmp, :convert; from = :sph, to = :pol)
@test locs_tmp[1, :loc_radius] == 1.0
@test locs_tmp[1, :loc_theta] == 0.0

@info "Test: edit!(locs, :convert; from = :sph, to = :pol)"
locs_tmp = deepcopy(locs)
locs_tmp[1, :loc_theta_sph] = 0
locs_tmp[1, :loc_phi_sph] = 0
edit!(locs_tmp, :convert; from = :sph, to = :pol)
@test locs_tmp[1, :loc_radius] == 1.0
@test locs_tmp[1, :loc_theta] == 0.0

@info "Test: edit(obj, :locs)"
eeg_tmp = deepcopy(eeg)
@test loc1(eeg_tmp, "Fp1") == (
    label = "Fp1",
    loc_radius = 0.51,
    loc_theta = 108.0,
    loc_x = -0.31,
    loc_y = 0.95,
    loc_z = -0.03,
    loc_radius_sph = 1.0,
    loc_theta_sph = 108.0,
    loc_phi_sph = -2.0,
)
eeg_tmp = edit(eeg_tmp, :locs; ch = "Fp1", x = 0.5)
@test loc1(eeg_tmp, "Fp1") == (
    label = "Fp1",
    loc_radius = 0.51,
    loc_theta = 108.0,
    loc_x = 0.5,
    loc_y = 0.95,
    loc_z = -0.03,
    loc_radius_sph = 1.0,
    loc_theta_sph = 108.0,
    loc_phi_sph = -2.0,
)
edit!(eeg_tmp, :locs; ch = "Fp1", x = 0.5)
@test loc1(eeg_tmp, "Fp1") == (
    label = "Fp1",
    loc_radius = 0.51,
    loc_theta = 108.0,
    loc_x = 0.5,
    loc_y = 0.95,
    loc_z = -0.03,
    loc_radius_sph = 1.0,
    loc_theta_sph = 108.0,
    loc_phi_sph = -2.0,
)

@info "Test: edit(locs, :flip; axis = :x)"
@test locs[1, :loc_x]≈₂-0.31
locs2 = edit(locs, :flip; axis = :x)
@test locs2[1, :loc_x]≈₂0.31

@info "Test: edit(locs, :flip; axis = :y)"
@test locs[1, :loc_y]≈₂0.95
locs2 = edit(locs, :flip; axis = :y)
@test locs2[1, :loc_y]≈₂-0.95

@info "Test: edit(locs, :flip; axis = :z)"
@test locs[1, :loc_z]≈₂-0.03
locs2 = edit(locs, :flip; axis = :z)
@test locs2[1, :loc_z]≈₂0.03

@info "Test: edit(locs, :scale)"
@test locs[1, :loc_radius] == 0.511
@test locs[1, :loc_radius_sph] == 1.0
locs2 = edit(locs, :scale; r = 1.2)
@test locs2[1, :loc_radius] ≈ 0.511 * 1.2
@test locs2[1, :loc_radius_sph] == 1.2

@info "Test: edit(locs, :normalize)"
@test locs[1, :loc_radius] == 0.511
@test locs[1, :loc_radius_sph] == 1.0
locs2 = edit(locs, :normalize)
@test locs2[1, :loc_radius] == 1.0
@test locs2[1, :loc_radius_sph] == 1.0

@info "Test: edit(locs, :swapxy)"
@test locs[1, :loc_theta] == 108.0
@test locs2[1, :loc_theta_sph] == 108.0
locs2 = edit(locs, :swapxy)
@test locs2[1, :loc_theta] == 198.0
@test locs2[1, :loc_theta_sph] == -162.0

@info "Test: edit(locs, :rotate; axis = :x)"
@test locs[1, :loc_radius] == 0.511
@test locs[1, :loc_theta] == 108.0
@test locs[1, :loc_theta_sph] == 108.0
@test locs[1, :loc_phi_sph] == -2.0
locs2 = edit(locs, :rotate; axis = :x, a = 20)
@test locs2[1, :loc_radius] == 0.511
@test locs2[1, :loc_theta] == 108.0
@test locs2[1, :loc_theta_sph]≈₂108.84
@test locs2[1, :loc_phi_sph]≈₂16.99

@info "Test: edit(locs, :rotate; axis = :y)"
@test locs[1, :loc_radius] == 0.511
@test locs[1, :loc_theta] == 108.0
@test locs[1, :loc_theta_sph] == 108.0
@test locs[1, :loc_phi_sph] == -2.0
locs2 = edit(locs, :rotate; axis = :y, a = 20)
@test locs2[1, :loc_radius] == 0.511
@test locs2[1, :loc_theta] == 108.0
@test locs2[1, :loc_theta_sph]≈₂107.63
@test locs2[1, :loc_phi_sph]≈₂4.18

@info "Test: edit(locs, :rotate; axis = :z)"
@test locs[1, :loc_radius] == 0.511
@test locs[1, :loc_theta] == 108.0
@test locs[1, :loc_theta_sph] == 108.0
@test locs[1, :loc_phi_sph] == -2.0
locs2 = edit(locs, :rotate; axis = :z, a = 20)
@test locs2[1, :loc_radius] == 0.511
@test locs2[1, :loc_theta] == 128.0
@test locs2[1, :loc_theta_sph] == 128.0
@test locs2[1, :loc_phi_sph] == -2.0

@info "Test: edit(locs, :generate)"
locs_tmp = edit(locs_tmp, :generate)
eeg_tmp = edit(eeg_tmp, :locs, :generate)
@test locs_tmp isa DataFrame
@test eeg_tmp isa NA.NEURO

@info "Test: edit(locs, :shift)"
@test edit(locs, :shift; y = 0.2) isa DataFrame

##
## values (geometry) and in-place variants
##

xyz(l, i) = [l[i, :loc_x], l[i, :loc_y], l[i, :loc_z]]
coords(l) = Matrix(l[!, [:loc_x, :loc_y, :loc_z]])

@info "Test: coordinate conversions values"
# polar/spherical angles in degrees: theta from +x (right) towards +y (nose), phi = elevation
@test all(
    pol2cart(1.0, 90.0) .≈ (0.0, 1.0) .|| abs.(pol2cart(1.0, 90.0) .- (0.0, 1.0)) .< 1e-12,
)
@test collect(pol2cart(2.0, 180.0)) ≈ [-2.0, 0.0] atol = 1e-12
@test collect(sph2cart(1.0, 0.0, 90.0)) ≈ [0.0, 0.0, 1.0] atol = 1e-12
@test collect(sph2cart(2.0, 90.0, 0.0)) ≈ [0.0, 2.0, 0.0] atol = 1e-12
r_tmp, t_tmp, p_tmp = cart2sph(0.0, 0.0, 2.0)
@test r_tmp ≈ 2.0 && p_tmp ≈ 90.0
@test collect(cart2sph(sph2cart(1.5, -120.0, 30.0)...)) ≈ [1.5, -120.0, 30.0]
@test collect(cart2pol(pol2cart(1.5, 135.0)...)) ≈ [1.5, 135.0]
# sph2pol: azimuthal projection, radius = horizontal distance
@test collect(sph2pol(1.0, 30.0, 0.0)) ≈ [1.0, 30.0]
@test sph2pol(1.0, 30.0, 90.0)[1] ≈ 0.0 atol = 1e-12
# pol2sph: the polar layout on the equator
@test pol2sph(0.8, 45.0) == (0.8, 45.0, 0.0)

@info "Test: edit(locs, :convert; from = :pol)"
lp = DataFrame(:label => ["a", "b", "c"], :loc_radius => [1.0, 1.0, 0.5],
    :loc_theta => [0.0, 90.0, 180.0],
    :loc_x => zeros(3), :loc_y => zeros(3), :loc_z => zeros(3),
    :loc_radius_sph => zeros(3),
    :loc_theta_sph => zeros(3), :loc_phi_sph => zeros(3))
l2 = edit(lp, :convert; from = :pol, to = :cart)
@test l2[!, :loc_x] ≈ [1.0, 0.0, -0.5] atol = 1e-12
@test l2[!, :loc_y] ≈ [0.0, 1.0, 0.0] atol = 1e-12
@test lp[!, :loc_x] == zeros(3)
l3 = deepcopy(lp)
edit!(l3, :convert; from = :pol, to = :cart)
@test l3 == l2
l2 = edit(lp, :convert; from = :pol, to = :sph)
@test l2[!, :loc_radius_sph] == [1.0, 1.0, 0.5]
@test l2[!, :loc_theta_sph] == [0.0, 90.0, 180.0]
@test l2[!, :loc_phi_sph] == zeros(3)
l3 = deepcopy(lp)
edit!(l3, :convert; from = :pol, to = :sph)
@test l3 == l2

@info "Test: edit(locs, :convert), edit(locs, :flip), edit(locs, :rotate): arguments"
let l = edit(locs, :flip; axis = :x, polar = false, spherical = false)
    r = edit(l, :convert; from = :cart, to = [:pol, :sph])
    @test r ==
          edit(
        edit(l, :convert; from = :cart, to = :sph), :convert; from = :cart, to = :pol,
    )
    @test r == edit(l, :convert; from = :cart, to = [:sph, :pol])
    @test r[1, :loc_theta] ≈ 72 atol = 0.5
    # the input is not changed
    @test l[!, :loc_theta] == locs[!, :loc_theta]
end
@test_throws ArgumentError edit(locs, :convert; from = :xyz, to = :sph)
@test_throws ArgumentError edit(locs, :convert; from = :cart, to = :xyz)
@test_throws ArgumentError edit(locs, :convert; from = :cart, to = [:sph, :cart])
@test_throws ArgumentError edit(locs, :convert; from = :cart, to = Symbol[])
@test_throws ArgumentError edit(locs, :flip; axis = :a)
@test_throws ArgumentError edit(locs, :rotate; axis = :a, a = 10)

@info "Test: edit!(locs, method), edit(obj, :locs, method), edit!(obj, :locs, method)"
let eeg = load_locs(
        eeg;
        file_name = joinpath(testfiles_path, "locs", "standard-10-20-cap19-elmiko.ced"),
    )
    for (method, kw) in (
        ((:flip, (; axis)) for axis in (:x, :y, :z))...,
        (:flip, (; axis = :y, polar = false)),
        ((:rotate, (; axis, a = 30)) for axis in (:x, :y, :z))...,
        (:scale, (; r = 2)), (:normalize, (;)), (:swapxy, (;)), (:center, (;)),
        (:shift, (; x = 0.1, z = -0.2)),
        (:convert, (; from = :cart, to = :sph)),
        (:convert, (; from = :cart, to = [:sph, :pol])),
        (:convert, (; from = :sph, to = :cart)),
        (:generate, (;)),
    )
        l0 = deepcopy(eeg.locs)
        l1 = edit(eeg.locs, method; kw...)
        # the input is not changed
        @test isequal(eeg.locs, l0)
        l2 = deepcopy(l0)
        @test isnothing(edit!(l2, method; kw...))
        @test isequal(l2, l1)
        l2 = deepcopy(l0)
        @test isnothing(getfield(NA, Symbol(:_locs_, method, :!))(l2; kw...))
        @test isequal(l2, l1)

        e1 = edit(eeg, :locs, method; kw...)
        @test isequal(eeg.locs, l0)
        @test isequal(e1.locs, l1)
        @test length(e1.history) == length(eeg.history) + 1
        e2 = deepcopy(eeg)
        @test isnothing(edit!(e2, :locs, method; kw...))
        @test isequal(e2.locs, l1)
        @test e2.history == e1.history
        # the call in the history gives the same locations
        @test startswith(e1.history[end], "edit(obj, :locs, :$method")
        ex = Meta.parse(e1.history[end])
        @test isequal(@eval(let obj = $eeg; $ex; end).locs, l1)
    end
    @test edit(eeg, :locs, :flip; axis = :x).history[end] ==
          "edit(obj, :locs, :flip; axis=:x)"

    @test_throws ArgumentError edit(eeg.locs, :mirror)
    @test_throws ArgumentError edit(eeg.locs, :flip; axis = :x, a = 10)
    @test_throws ArgumentError edit(eeg.locs, :generate; r = 1)
    @test_throws UndefKeywordError edit(eeg.locs, :flip)
    @test_throws ArgumentError edit(eeg, :channels, :flip; axis = :x)
    e1 = deepcopy(eeg)
    @test_throws ArgumentError edit!(e1, :locs, :rotate; axis = :a, a = 10)
    @test isequal(e1.locs, eeg.locs) && e1.history == eeg.history
    e1.locs = e1.locs[1:0, :]
    @test_throws ArgumentError edit!(e1, :locs, :flip; axis = :x)
end

@info "Test: edit(locs, :flip) values"
l2 = edit(locs, :flip; axis = :x)
@test l2[!, :loc_x] ≈ -locs[!, :loc_x]
@test l2[!, :loc_y] == locs[!, :loc_y]
# flipping twice restores the locations
@test coords(edit(edit(locs, :flip; axis = :y), :flip; axis = :y)) ≈ coords(locs)
@test mod.(edit(edit(locs, :flip; axis = :x), :flip; axis = :x)[!, :loc_theta], 360) ≈
      mod.(locs[!, :loc_theta], 360)
@test edit(locs, :flip; axis = :z)[!, :loc_phi_sph] ≈ -locs[!, :loc_phi_sph]
# Fp1 (left, θ = 108°) → right (θ = 72°)
@test edit(locs, :flip; axis = :x)[1, :loc_theta] ≈ 72.0

@info "Test: edit(locs, :rotate) values"
# rotations keep distances from the origin; 360° restores the locations
for axis in (:x, :y, :z)
    local l2 = edit(locs, :rotate; axis, a = 37)
    @test sqrt.(sum(abs2, coords(l2); dims = 2)) ≈ sqrt.(sum(abs2, coords(locs); dims = 2))
    @test coords(edit(locs, :rotate; axis, a = 360)) ≈ coords(locs) atol = 1e-10
end
# 90° about z: (x, y) → (-y, x)
l2 = edit(locs, :rotate; axis = :z, a = 90)
@test l2[!, :loc_x] ≈ -locs[!, :loc_y] atol = 1e-10
@test l2[!, :loc_y] ≈ locs[!, :loc_x] atol = 1e-10
# 90° about x: (y, z) → (-z, y)
l2 = edit(locs, :rotate; axis = :x, a = 90)
@test l2[!, :loc_y] ≈ -locs[!, :loc_z] atol = 1e-10
@test l2[!, :loc_z] ≈ locs[!, :loc_y] atol = 1e-10
# 90° about y: (z, x) → (-x, z)
l2 = edit(locs, :rotate; axis = :y, a = 90)
@test l2[!, :loc_z] ≈ -locs[!, :loc_x] atol = 1e-10
@test l2[!, :loc_x] ≈ locs[!, :loc_z] atol = 1e-10

@info "Test: edit(locs, :scale) / edit(locs, :normalize) values"
l2 = edit(locs, :scale; r = 2)
@test coords(l2) ≈ 2 .* coords(locs)
@test l2[!, :loc_radius] ≈ 2 .* locs[!, :loc_radius]
l2 = edit(locs, :scale; r = 2, cart = false, spherical = false)
@test coords(l2) == coords(locs)
l2 = edit(edit(locs, :scale; r = 3), :normalize)
@test maximum(l2[!, :loc_radius]) ≈ 1.0
@test maximum(l2[!, :loc_radius_sph]) ≈ 1.0

@info "Test: edit(locs, :swapxy) values"
# (x, y) → (-y, x): a 90° rotation about z, as edit(locs, :rotate; axis = :z, a = 90)
l2 = edit(locs, :swapxy)
@test l2[!, :loc_x] ≈ -locs[!, :loc_y]
@test l2[!, :loc_y] ≈ locs[!, :loc_x]
@test coords(l2) ≈ coords(edit(locs, :rotate; axis = :z, a = 90)) atol = 1e-10
@test mod.(l2[!, :loc_theta], 360) ≈ mod.(locs[!, :loc_theta] .+ 90, 360)
@test coords(foldl((l, _) -> edit(l, :swapxy), 1:4; init = locs)) ≈ coords(locs)
# swap + flip x = an exact exchange of the axes
l2 = edit(edit(locs, :swapxy), :flip; axis = :x)
@test l2[!, :loc_x] ≈ locs[!, :loc_y] && l2[!, :loc_y] ≈ locs[!, :loc_x]

@info "Test: edit(locs, :center) values"
l2 = edit(edit(locs, :shift; x = 0.3, y = -0.2), :center)
cz = findfirst(==("Cz"), l2[!, :label])
@test l2[cz, :loc_x] ≈ 0.0 atol = 1e-12
@test l2[cz, :loc_y] ≈ 0.0 atol = 1e-12
@test_throws ArgumentError edit(locs[[1, 2], :], :center)

@info "Test: edit(locs, :shift) values"
l2 = edit(locs, :shift; x = 0.1, y = 0.2, z = -0.3)
@test coords(l2) ≈ coords(locs) .+ [0.1 0.2 -0.3]
# spherical / polar coordinates are recomputed from the moved Cartesian ones
@test l2[!, :loc_radius_sph] ≈ sqrt.(sum(abs2, coords(l2); dims = 2))[:]
eeg_tmp = deepcopy(eeg)
edit!(eeg_tmp, :locs, :shift; z = 1)
@test eeg_tmp.locs[!, :loc_z] ≈ eeg.locs[!, :loc_z] .+ 1

@info "Test: edit(locs, :generate) values"
lg = DataFrame(:label => ["Cz", "Fpz", "Oz", "T7", "T8", "Fp1-F3", "xyz"],
    :loc_radius => zeros(7),
    :loc_theta => zeros(7), :loc_x => zeros(7), :loc_y => zeros(7), :loc_z => zeros(7),
    :loc_radius_sph => zeros(7), :loc_theta_sph => zeros(7), :loc_phi_sph => zeros(7))
lg = edit(lg, :generate)
# 10/10 positions on the unit sphere: Cz on top, Fpz in front, Oz at the back, T7 left, T8 right
@test xyz(lg, 1) ≈ [0.0, 0.0, 1.0] atol = 1e-3
@test lg[2, :loc_y] > 0.9 && abs(lg[2, :loc_x]) < 1e-3
@test lg[3, :loc_y] < -0.9 && abs(lg[3, :loc_x]) < 1e-3
@test lg[4, :loc_x] < -0.9
@test lg[5, :loc_x] > 0.9
# bipolar label: the first electrode (Fp1) is used
@test lg[6, :loc_x] < 0 && lg[6, :loc_y] > 0.9
# unknown label: not moved
@test xyz(lg, 7) == [0.0, 0.0, 0.0]
# equator Fpz–T7–Oz in 10 steps of 18°; no two electrodes at the same position (only aliases,
# e.g. T3 and T7); inferior electrodes (9/10) below the equator
eq = ["Fpz", "Fp1", "AF7", "F7", "FT7", "T7", "TP7", "P7", "PO7", "O1", "Oz"]
c1010 = [
    eq;
    [
        "AF3",
        "F3",
        "F9",
        "FC5",
        "C3",
        "T9",
        "CP5",
        "TP9",
        "P3",
        "P9",
        "PO3",
        "Fp2",
        "AF8",
        "PO8",
        "O2",
    ]
]
lg = DataFrame(
    :label => c1010,
    [
        c => zeros(length(c1010)) for c in
        (
            :loc_radius,
            :loc_theta,
            :loc_x,
            :loc_y,
            :loc_z,
            :loc_radius_sph,
            :loc_theta_sph,
            :loc_phi_sph,
        )
    ]...,
)
lg = edit(lg, :generate)
p = [xyz(lg, i) for i = 1:DataFrames.nrow(lg)]
@test all(i -> acosd(clamp(sum(p[i] .* p[i + 1]), -1, 1)) ≈ 18, 1:(length(eq) - 1))
@test all(abs(sum(abs2, q) - 1) < 1e-9 for q in p)
@test all(sum(abs2, p[i] .- p[j]) > 1e-6 for i in eachindex(p) for j = 1:(i - 1))
@test all(p[findfirst(==(l), c1010)][3] < 0 for l in ("F9", "T9", "TP9", "P9"))
eeg_tmp = edit(eeg, :locs, :generate)
@test eeg_tmp.locs[1, :label] == "Fp1"
edit!(eeg_tmp, :locs, :generate)
@test eeg_tmp.locs == edit(eeg, :locs, :generate).locs

@info "Test: add_locs() values"
eeg_tmp = add_locs(eeg; locs = locs)
fp1 = findfirst(==("Fp1"), eeg_tmp.locs[!, :label])
@test xyz(eeg_tmp.locs, fp1) == xyz(locs, findfirst(==("Fp1"), locs[!, :label]))

@info "Test: edit(obj, :locs) values"
eeg_tmp = edit(eeg, :locs; ch = "Fp1", theta = 100.0, system = "Other", unit = "mm")
@test eeg_tmp.locs[findfirst(==("Fp1"), eeg_tmp.locs.label), :loc_theta] == 100
@test locs_coord(eeg_tmp) == (system = "Other", unit = "mm", guessed = false)
@test eeg_tmp.history[end] ==
      "edit(obj, :locs; ch=\"Fp1\", theta=100.0, system=\"Other\", unit=\"mm\")"
@test_throws ArgumentError edit(eeg, :locs; ch = "no_such_channel", x = 1.0)
# coordinates without ch, ch without coordinates: error (no editor window is opened)
@test_throws ArgumentError edit(eeg, :locs; x = 1.0)
@test_throws ArgumentError edit(eeg, :locs; ch = "Fp1")
@test_throws ArgumentError edit(eeg, :locs; ch = "Fp1", x = 1.0, gui = true)
@test_throws ArgumentError edit!(eeg, :locs; name = "x")

@info "Test: edit() interactive editor"
# the editor is built without displaying it; widgets are driven programmatically
ed = NA._edit_build(eeg)
c = ed.ctl
@test ed.cur[] == 1
c[:next].clicks[] += 1
@test ed.cur[] == 2
c[:prev].clicks[] += 1
c[:prev].clicks[] += 1
@test ed.cur[] == nchannels(eeg)
ed.cur[] = 1
r1 = findfirst(==("Fp1"), ed.obj.locs[!, :label])
x0 = ed.obj.locs[r1, :loc_x]
NA.GLMakie.Makie.set!(c[:coord][:loc_x], "0.5")
@test ed.obj.locs[r1, :loc_x] == 0.5
# a typed coordinate is committed when the box loses focus
c[:coord][:loc_y].focused[] = true
c[:coord][:loc_y].displayed_string[] = "0.25"
c[:coord][:loc_y].focused[] = false
@test ed.obj.locs[r1, :loc_y] == 0.25
c[:undo].clicks[] += 1
@test NA._el_numchar('5') && !NA._el_numchar('a')
c[:undo].clicks[] += 1
@test ed.obj.locs[r1, :loc_x] == x0
c[:flip].clicks[] += 1
@test ed.obj.locs[r1, :loc_x] ≈ -x0
c[:undo].clicks[] += 1
# values typed in the numeric boxes are used without pressing Enter
y0 = ed.obj.locs[r1, :loc_y]
c[:tb_rot].displayed_string[] = "90"
c[:rot].clicks[] += 1
# rotation around the X axis (default): x is kept, y changes
@test ed.obj.locs[r1, :loc_x] ≈ x0
@test !isapprox(ed.obj.locs[r1, :loc_y], y0)
c[:undo].clicks[] += 1
@test ed.obj.locs[r1, :loc_y] == y0
c[:tb_scale].displayed_string[] = "85"
c[:scale].clicks[] += 1
@test ed.obj.locs[r1, :loc_x] ≈ 85 * x0
c[:norm].clicks[] += 1
@test maximum(
    sqrt.(ed.obj.locs.loc_x .^ 2 .+ ed.obj.locs.loc_y .^ 2 .+ ed.obj.locs.loc_z .^ 2),
) ≈ 1
NA.GLMakie.Makie.set!(c[:label], "Fp1x")
@test labels(ed.obj)[1] == "Fp1x"
@test "Fp1x" in ed.obj.locs[!, :label]
# changes of the channels are recorded in the history
@test ed.obj.history[end] == "edit(obj, :channels; ch=\"Fp1\", name=\"Fp1x\")"
c[:type].i_selected[] = findfirst(==("eog"), c[:type].options[])
@test channel_type(ed.obj; ch = "Fp1x") == "eog"
@test startswith(ed.obj.history[end], "edit(obj, :channels; ch=\"Fp1x\", type=\"eog\"")
c[:unit].i_selected[] = findfirst(==("mV"), c[:unit].options[])
@test ed.obj.history[end] == "edit(obj, :channels; ch=\"Fp1x\", unit=\"mV\")"
# deleting needs a confirming second click
c[:delete].clicks[] += 1
@test nchannels(ed.obj) == nchannels(eeg)
c[:delete].clicks[] += 1
@test nchannels(ed.obj) == nchannels(eeg) - 1
f_tmp = joinpath(mktempdir(), "edit.ced")
c[:file].displayed_string[] = f_tmp
c[:save].clicks[] += 1
@test isfile(f_tmp)
c[:load].clicks[] += 1
@test occursin("loaded", c[:status][])
@test !ed.applied[]
c[:apply].clicks[] += 1
@test ed.applied[]
# the input object is not modified by the editor
@test labels(eeg)[1] == "Fp1"
@test nchannels(eeg) == nchannels(ed.obj) + 1

@info "Test: info(obj, :locs; ch) print"
out = mktemp() do path, io
    redirect_stdout(io) do
        return info(eeg, :locs; ch = "Fp1")
    end
    flush(io)
    return read(path, String)
end
@test occursin("Fp1", out) && !occursin("Fp2", out)

@info "Test: locs_coord(), edit!(obj, :locs): system, unit"
# unit guessed from the head size (median distance from the origin)
l1 = DataFrame(:label => ["a", "b", "c"], :loc_x => [0.08, 0.0, -0.08],
    :loc_y => [0.0, 0.09, 0.0], :loc_z => [0.0, 0.0, 0.085])
@test NA._locs_guess_unit(l1) == "m"
l1.loc_x .*= 100;
l1.loc_y .*= 100;
l1.loc_z .*= 100
@test NA._locs_guess_unit(l1) == "cm"
l1.loc_x .*= 10;
l1.loc_y .*= 10;
l1.loc_z .*= 10
@test NA._locs_guess_unit(l1) == "mm"
l1.loc_x ./= 85;
l1.loc_y ./= 85;
l1.loc_z ./= 85
@test NA._locs_guess_unit(l1) == ""
@test NA._locs_unit_name("millimeter") == "mm" &&
      NA._locs_unit_name("n/a") == ""
# no stored values: guessed (the .ced locations are on the unit sphere)
e2 = deepcopy(eeg)
c = locs_coord(e2)
@test c.system == "" && c.unit == "" && c.guessed
edit!(e2, :locs; system = "Other", unit = "mm")
@test locs_coord(e2) == (system = "Other", unit = "mm", guessed = false)
# copy
e4 = edit(eeg, :locs; system = "CapTrak", unit = "cm")
@test locs_coord(e4) == (system = "CapTrak", unit = "cm", guessed = false)
@test locs_coord(eeg).guessed
@test occursin("edit(obj, :locs; system=", e2.history[end])
# deleting channels keeps the stored values
delete_channel!(e2; ch = "Fp1")
@test locs_coord(e2).unit == "mm" && !locs_coord(e2).guessed
# one channel moved: the stored values still apply
e2.locs[1, :loc_x] += 0.1
@test locs_coord(e2) == (system = "Other", unit = "mm", guessed = false)
# rescaled: the unit and the system no longer apply
edit!(e2.locs, :scale; r = 10.0)
@test locs_coord(e2).guessed && locs_coord(e2).system == ""
# rotated: the system no longer applies, the unit does
e7 = edit(eeg, :locs; system = "CapTrak", unit = "mm")
edit!(e7.locs, :rotate; axis = :z, a = 30)
@test locs_coord(e7) == (system = "", unit = "mm", guessed = false)
# unknown stored unit: guessed, system kept
e3 = deepcopy(eeg)
edit!(e3, :locs; system = "CapTrak", unit = "")
@test locs_coord(e3).system == "CapTrak" && locs_coord(e3).guessed
@test_throws ArgumentError edit!(e3, :locs; unit = "inch")
e5 = deepcopy(eeg)
e5.locs = NA._initialize_locs()
@test_throws ArgumentError edit!(e5, :locs; unit = "mm")
# ELC files: UnitPosition
e6 = deepcopy(eeg)
load_locs!(e6; file_name = joinpath(testfiles_path, "locs", "locs.elc"))
@test locs_coord(e6) == (system = "", unit = "mm", guessed = false)

@info "Test: edit(locs, :normalize) on empty locs"
@test_throws "cannot be empty" edit(NA._initialize_locs(), :normalize)

true
