@info "Test: tdcs_dose()"
@test tdcs_dose(current = 2.0, pad_area = 35, duration = 1200)[1] == 2.4

@info "Test: ect_charge()"
@test ect_charge(pw = 0.5, pint = 10, pf = 10, duration = 10) == 0.5

@info "Test: tacs_dose()"
@test round(
    tacs_dose(
        current = 2.0,
        pad_area = 35,
        duration = 1200,
        frequency = 1,
        phase = 0,
        offset = 0,
    )[1],
    digits = 2,
) == 0.76

@info "Test: tpcs_dose()"
@test tpcs_dose(current = 2.0, pad_area = 35, duration = 1200, pw = 10, isi = 100)[1] ==
      0.24

@info "Test: stimulation dose values"
# tDCS 2 mA, 35 cm², 1200 s: charge 2.4 C, current density 2 mA / 35 cm² = 0.571 A/m², charge density 0.686 kC/m²
d = tdcs_dose(; current = 2.0, pad_area = 35, duration = 1200)
@test d.charge ≈ 2.4
@test d.current_density ≈ 0.002 / 0.0035
@test d.charge_density ≈ 2.4e-3 / 0.0035
# tACS 2 mA peak-to-peak: effective current = mean |1 mA × sin| = 2/π mA
d = tacs_dose(;
    current = 2.0,
    pad_area = 35,
    duration = 1200,
    frequency = 1,
    phase = 0,
    offset = 0,
)
@test d.charge ≈ 2 / π * 1e-3 * 1200 rtol = 1e-5
@test d.current_density ≈ 2 / π * 1e-3 / 0.0035 rtol = 1e-5
# tPCS: duty cycle pw / isi
d = tpcs_dose(; current = 2.0, pad_area = 35, duration = 1200, pw = 10, isi = 100)
@test d.charge ≈ 0.2e-3 * 1200
@test d.current_density ≈ 0.2e-3 / 0.0035
# ECT: charge = pw × current × frequency × duration (mC)
@test ect_charge(pw = 1.0, pint = 800, pf = 50, duration = 5) == 200.0

@info "Test: nibs_montage()"
# TES: anode and cathode, total current split among the electrodes
m = nibs_montage(; anode = "F3", cathode = "Fp2", current = 2, width = 50, height = 70)
@test m isa NA.NIBSMONTAGE && m.type === :tes
@test m.elements.label == ["F3", "Fp2"] && m.elements.current == [2.0, -2.0]
@test m.elements.channel == [1, 2] && m.elements.thickness == [[4.0], [4.0]]
@test all(isnan, m.elements.x) && m.cap == "EEG10-10_UI_Jurak_2007"
hd = nibs_montage(;
    anode = "C3",
    cathode = ["FC1", "FC5", "CP1", "CP5"],
    current = 2,
    shape = :ellipse,
    width = 12,
    height = 12,
)
@test hd.elements.current == [2.0, -0.5, -0.5, -0.5, -0.5] &&
      all(==(:ellipse), hd.elements.shape)
# labels and currents, coordinates, connected electrodes (one channel)
m2 = nibs_montage(; label = ["a", "b", "c"], current = [1, -1, -1], channel = [1, 2, 2],
    x = [0, 10, 20], y = 0, z = 50, frame = :ras, thickness = [4, 1, 4])
@test m2.elements.x == [0.0, 10.0, 20.0] && m2.frame === :ras &&
      m2.elements.thickness[1] == [4.0, 1.0, 4.0]
# TMS
t = nibs_montage(;
    type = :tms,
    label = "C3",
    ydir = "Cz",
    coil = "Magstim_70mm_Fig8.ccd",
    intensity = 60,
)
@test t.type === :tms && t.elements.coil == ["Magstim_70mm_Fig8.ccd"] &&
      t.elements.intensity == [60.0]
@test t.elements.distance == [4.0] && t.elements.didt == [1.0] && t.elements.ydir == ["Cz"]
@test sprint(show, m) == "NIBSMONTAGE(tes, 2 electrodes)"
@test occursin("Fp2", sprint(show, MIME("text/plain"), m))
# errors: currents not summing to 0, one channel with two currents, sizes, missing parameters
@test_throws ArgumentError nibs_montage(; label = ["a", "b"], current = [1, -0.5])
@test_throws ArgumentError nibs_montage(;
    label = ["a", "b", "c"],
    current = [1, -1, 0],
    channel = [1, 2, 2],
)
@test_throws ArgumentError nibs_montage(;
    anode = "F3",
    cathode = "Fp2",
    current = 2,
    width = 0,
)
@test_throws ArgumentError nibs_montage(;
    anode = "F3",
    cathode = "Fp2",
    current = 2,
    shape = :star,
)
@test_throws ArgumentError nibs_montage(; anode = "F3", current = 2)
@test_throws ArgumentError nibs_montage(; label = "F3", current = 0)
@test_throws ArgumentError nibs_montage(; label = ["a", "b"])
@test_throws ArgumentError nibs_montage(;
    label = ["a", "b"],
    current = [1, -1],
    width = [50, 50, 50],
)
@test_throws ArgumentError nibs_montage(; type = :tms, label = "C3", current = 1)
@test_throws ArgumentError nibs_montage(; type = :tms, label = "C3", intensity = 120)
@test_throws ArgumentError nibs_montage(; type = :tes, label = ["", "b"], current = [1, -1])

@info "Test: nibs_protocol()"
p = nibs_protocol(;
    type = :tDCS,
    montage = m,
    duration = 1200,
    ramp_in = 30,
    ramp_out = 30,
    sessions = 10,
)
@test p isa NA.NIBSPROTOCOL && p.duration == 1200 && p.sessions == 10 && isempty(p.waveform)
# printed text of info(x)
function info_text(x; kwargs...)
    file = tempname()
    open(io -> redirect_stdout(() -> info(x; kwargs...), io), file, "w")
    return read(file, String)
end
out = info_text(m)
@test occursin("injected current: 2 mA", out) && occursin("sum of the currents: 0 mA", out)
out = info_text(p)
@test occursin("sessions: 10", out) && occursin("injected current: 2 mA", out)
@test occursin("NIBSCOIL", info_text(nibs_coil()))
p_acs = nibs_protocol(; type = :tACS, montage = m, duration = 1200, frequency = 10)
@test p_acs.waveform == Dict{Symbol, Any}(:frequency => 10.0, :phase => 0.0, :offset => 0.0)
@test nibs_protocol(; type = :tRNS, montage = m, duration = 600).waveform[:band] ==
      (100.0, 640.0)
p_pcs = nibs_protocol(; type = :tPCS, montage = m, duration = 1200, pw = 10, isi = 100)
@test p_pcs.waveform[:polarity] === :mono
# TMS: duration from the pulse sequence
@test nibs_protocol(; type = :TMS, montage = t).duration == 0
@test nibs_protocol(; type = :TMS, montage = t, pulses = 10, isi = 5).duration == 45
@test nibs_protocol(;
    type = :rTMS,
    montage = t,
    frequency = 10,
    pulses = 40,
    trains = 75,
    iti = 26,
).duration ≈ 75 * 4 + 74 * 26
p_ctbs = nibs_protocol(; type = :cTBS, montage = t)
@test p_ctbs.waveform[:pulses] == 600 && p_ctbs.duration ≈ 199 / 5 + 0.04
# iTBS: 20 trains of 10 bursts every 10 s
@test nibs_protocol(; type = :iTBS, montage = t).duration ≈ 19 * 10 + 9 / 5 + 0.04
@test sprint(show, p) == "NIBSPROTOCOL(tDCS, 1200.0 s)"
# motor threshold (% MSO) and intensity relative to it (% MT) → stimulator output (% MSO)
p_mt = nibs_protocol(;
    type = :rTMS,
    montage = t,
    frequency = 10,
    pulses = 40,
    mt = 50,
    mt_intensity = 120,
)
@test p_mt.waveform[:mt] == 50 && p_mt.waveform[:mt_type] === :rmt &&
      p_mt.waveform[:mt_intensity] == 120
@test p_mt.waveform[:intensity] ≈ 60
@test occursin("mt = 50.0", sprint(show, MIME("text/plain"), p_mt))
t0 = nibs_montage(; type = :tms, label = "C3")
p_mt =
    nibs_protocol(; type = :cTBS, montage = t0, mt = 45, mt_type = :amt, mt_intensity = 80)
@test p_mt.waveform[:mt_type] === :amt && p_mt.waveform[:intensity] ≈ 36
p_mt = nibs_protocol(; type = :TMS, montage = t, mt = 55)
@test p_mt.waveform[:mt] == 55 && isnothing(p_mt.waveform[:intensity])
@test isnothing(nibs_protocol(; type = :TMS, montage = t).waveform[:mt])
# errors: TES, range, > 100 % MSO, montage intensity (60 % MSO) different
@test_throws ArgumentError nibs_protocol(;
    type = :tDCS,
    montage = m,
    duration = 60,
    mt = 50,
)
@test_throws ArgumentError nibs_protocol(; type = :TMS, montage = t, mt = 0)
@test_throws ArgumentError nibs_protocol(;
    type = :TMS,
    montage = t,
    mt = 50,
    mt_type = :xmt,
)
@test_throws ArgumentError nibs_protocol(;
    type = :TMS,
    montage = t,
    mt = 90,
    mt_intensity = 120,
)
@test_throws ArgumentError nibs_protocol(;
    type = :TMS,
    montage = t,
    mt = 50,
    mt_intensity = 110,
)
# errors: wrong montage type, parameters of other types, missing parameters, ramps
@test_throws ArgumentError nibs_protocol(; type = :tDCS, montage = t, duration = 1200)
@test_throws ArgumentError nibs_protocol(;
    type = :rTMS,
    montage = m,
    frequency = 1,
    pulses = 10,
)
@test_throws ArgumentError nibs_protocol(;
    type = :tDCS,
    montage = m,
    duration = 1200,
    frequency = 10,
)
@test_throws ArgumentError nibs_protocol(; type = :tACS, montage = m, duration = 1200)
@test_throws ArgumentError nibs_protocol(; type = :tDCS, montage = m)
@test_throws ArgumentError nibs_protocol(;
    type = :tDCS,
    montage = m,
    duration = 60,
    ramp_in = 40,
    ramp_out = 40,
)
@test_throws ArgumentError nibs_protocol(; type = :TMS, montage = t, duration = 10)
@test_throws ArgumentError nibs_protocol(; type = :TMS, montage = t, pulses = 2)
@test_throws ArgumentError nibs_protocol(; type = :cTBS, montage = t, pulses = 100)
@test_throws ArgumentError nibs_protocol(;
    type = :tPCS,
    montage = m,
    duration = 60,
    pw = 10,
    isi = 5,
)
@test_throws ArgumentError nibs_protocol(;
    type = :tDCS,
    montage = m,
    duration = 60,
    sessions = 0,
)
@test_throws ArgumentError nibs_protocol(; type = :xTMS, montage = t)

@info "Test: tdcs_dose(), tacs_dose(), tpcs_dose() of protocols"
# 2 mA, 50 × 70 mm (35 cm²), 1200 s with 30 s ramps: 1170 s at full current
d = tdcs_dose(p)
@test d.label == ["F3", "Fp2"] && d.area == [35.0, 35.0]
@test d.charge ≈ [2.34, 2.34] && d.current_density ≈ fill(0.002 / 0.0035, 2)
# sham: the ramps only
@test tdcs_dose(
    nibs_protocol(;
        type = :tDCS,
        montage = m,
        duration = 1200,
        ramp_in = 30,
        ramp_out = 30,
        sham = true,
    ),
).charge ≈ [0.06, 0.06]
# HD: ellipses (π/4 × 12 × 12 mm²), 0.5 mA in the cathodes
d = tdcs_dose(nibs_protocol(; type = :tDCS, montage = hd, duration = 1200))
@test d.area[1] ≈ π / 4 * 1.44 && d.charge ≈ [2.4; fill(0.6, 4)]
# tACS: amplitude 2 mA, mean |2 sin| = 4/π mA
@test tacs_dose(p_acs).charge ≈ fill(4 / π * 1e-3 * 1200, 2) rtol = 1e-5
@test tpcs_dose(p_pcs).charge ≈ fill(0.2e-3 * 1200, 2)
@test_throws ArgumentError tdcs_dose(p_acs)
@test_throws ArgumentError tacs_dose(p)

true
