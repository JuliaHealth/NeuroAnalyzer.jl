export locs_generate
export locs_generate!

"""
    locs_generate(locs)

Generate Cartesian and spherical electrode coordinates according to the 10/10 international system.

Labels are matched case-insensitively. Bipolar labels (e.g. `Fp1-Fz`) are stripped to their first component before matching. Unrecognized labels are reported in a warning but left with their original (zero) coordinates.

# Arguments

- `locs::DataFrame`: channel location data

# Returns

- `DataFrame`: modified channel location data

# See also

`load_locs()`, `edit()`
"""
function locs_generate(locs::DataFrame)::DataFrame
    # create new dataset
    locs_new = deepcopy(locs)

    # work with lowercase labels for case-insensitive matching
    lab = lowercase.(locs[!, :label])

    # strip bipolar reference suffixes: "Fp1-Fz" → "fp1"
    m = match.(r"(.+)\-(.+)", lab)
    for idx in eachindex(lab)
        m[idx] !== nothing && (lab[idx] = m[idx].captures[1])
    end

    # strip concatenated reference labels: "Fp1Fz" → "fp1"
    m = match.(r"([a-z]+[0-9]+[0-9]?)([a-z]+[0-9]+)", lab)
    for idx in eachindex(lab)
        m[idx] !== nothing && (lab[idx] = m[idx].captures[1])
    end

    n = length(lab)
    x = zeros(n)
    y = zeros(n)
    z = zeros(n)

    # complete list of electrode labels handled by this function
    # used at the end to warn about unrecognized labels
    e_labels = [
        "cz", "c2", "c4", "c6", "t4", "t8", "t10",
        "c1", "c3", "c5", "t3", "t7", "t9",
        "fcz", "fc2", "fc4", "fc6", "fc8", "ft8", "fc10", "ft10",
        "fc1", "fc3", "fc5", "fc7", "ft7", "fc9", "ft9",
        "fz", "f2", "f4", "f6", "f8", "f10",
        "f1", "f3", "f5", "f7", "f9",
        "afz", "af2", "af4", "af6", "af8", "af1", "af3", "af5", "af7",
        "fpz", "fp2", "fp1",
        "cpz", "cp2", "cp4", "cp6", "cp8", "tp8", "tp10",
        "tp9", "cp1", "cp3", "cp5", "cp7", "tp7",
        "pz", "p2", "p4", "p6", "p8", "p10", "t6",
        "p1", "p3", "p5", "p7", "p9", "t5",
        "poz", "po2", "po4", "po6", "po8",
        "po1", "po3", "po5", "po7",
        "oz", "o2", "o1",
        "a1", "a2", "m1", "m2",
        "emg1", "emg2", "eog1", "eog2",
        "veog1", "veog2", "heog1", "heog2",
        "veog", "heog", "reog", "leog",
    ]

    # ------------------------------------------------------------------ #
    # Scalp electrodes of the 10-10 system on the unit sphere            #
    # (x: right, y: anterior, z: superior; Fpz = (0, 1, 0), Cz = (0, 0, 1))
    #                                                                    #
    # - midline Fpz–Oz: 8 steps of 22.5° (10% of nasion–inion):          #
    #   Fpz, AFz, Fz, FCz, Cz, CPz, Pz, POz, Oz                          #
    # - equator Fpz–T7–Oz: 10 steps of 18° (10% of the circumference):   #
    #   Fpz, Fp1, AF7, F7, FT7, T7, TP7, P7, PO7, O1, Oz                 #
    # - each row (AF, F, FC, C, CP, P, PO): the circle through its two   #
    #   equator electrodes and its midline electrode, divided into 4     #
    #   equal arcs on each side; the inferior electrodes (9/10) one arc  #
    #   beyond the equator (below it)                                    #
    # ------------------------------------------------------------------ #

    # electrodes (labels: aliases of one position) at position p
    function place!(labels, p)
        mask = in(labels).(lab)
        x[mask] .= p[1]
        y[mask] .= p[2]
        z[mask] .= p[3]
        return nothing
    end
    midline(m) = [0.0, cosd(m), sind(m)]
    # left of the midline (right: x mirrored)
    equator(e) = [-sind(e), cosd(e), 0.0]
    mirror(p) = [-p[1], p[2], p[3]]

    # point at fraction t of the arc from the left equator electrode (t = 0) to the midline
    # electrode (t = 1) of a row, on the circle through both equator electrodes and the
    # midline electrode
    function row_arc(e, m)
        pe, pm = equator(e), midline(m)
        n = LinearAlgebra.cross(pm .- pe, mirror(pe) .- pe)
        n ./= LinearAlgebra.norm(n)
        c = LinearAlgebra.dot(n, pe) .* n
        u = pe .- c
        rho = LinearAlgebra.norm(u)
        u ./= rho
        w = pm .- c
        v = w .- LinearAlgebra.dot(w, u) .* u
        v ./= LinearAlgebra.norm(v)
        a = atan(LinearAlgebra.dot(w, v), LinearAlgebra.dot(w, u))
        return t -> c .+ rho .* (cos(t * a) .* u .+ sin(t * a) .* v)
    end

    # rows: midline angle, equator angle (from Fpz), left electrodes from the equator towards
    # the midline (aliases in a tuple), midline electrode, right electrodes, inferior
    # electrodes (left, right)
    rows = [
        (22.5, 36, [("af7",), ("af5",), ("af3",), ("af1",)], "afz",
            [("af8",), ("af6",), ("af4",), ("af2",)], nothing),
        (45, 54, [("f7",), ("f5",), ("f3",), ("f1",)], "fz",
            [("f8",), ("f6",), ("f4",), ("f2",)], (("f9",), ("f10",))),
        (67.5, 72, [("ft7", "fc7"), ("fc5",), ("fc3",), ("fc1",)], "fcz",
            [("ft8", "fc8"), ("fc6",), ("fc4",), ("fc2",)],
            (("ft9", "fc9"), ("ft10", "fc10"))),
        (90, 90, [("t7", "t3"), ("c5",), ("c3",), ("c1",)], "cz",
            [("t8", "t4"), ("c6",), ("c4",), ("c2",)], (("t9",), ("t10",))),
        (112.5, 108, [("tp7", "cp7"), ("cp5",), ("cp3",), ("cp1",)], "cpz",
            [("tp8", "cp8"), ("cp6",), ("cp4",), ("cp2",)], (("tp9",), ("tp10",))),
        (135, 126, [("p7", "t5"), ("p5",), ("p3",), ("p1",)], "pz",
            [("p8", "t6"), ("p6",), ("p4",), ("p2",)], (("p9",), ("p10",))),
        (157.5, 144, [("po7",), ("po5",), ("po3",), ("po1",)], "poz",
            [("po8",), ("po6",), ("po4",), ("po2",)], nothing),
    ]
    for (m, e, left, mid, right, inferior) in rows
        arc = row_arc(e, m)
        for k = 0:3
            place!(left[k + 1], arc(k / 4))
            place!(right[k + 1], mirror(arc(k / 4)))
        end
        place!((mid,), midline(m))
        if !isnothing(inferior)
            place!(inferior[1], arc(-1 / 4))
            place!(inferior[2], mirror(arc(-1 / 4)))
        end
    end

    # frontopolar and occipital electrodes: on the equator
    place!(("fpz",), midline(0))
    place!(("fp1",), equator(18))
    place!(("fp2",), mirror(equator(18)))
    place!(("oz",), midline(180))
    place!(("o1",), equator(162))
    place!(("o2",), mirror(equator(162)))

    # ------------------------------------------------------------------ #
    # non-scalp electrodes: hardcoded Cartesian coordinates              #
    # these are approximations based on typical head-surface placement   #
    # ------------------------------------------------------------------ #

    # ear/mastoid references
    x[lab .== "a1"] .= -0.92
    y[lab .== "a1"] .= -0.23
    z[lab .== "a1"] .= -0.55
    x[lab .== "a2"] .= 0.92
    y[lab .== "a2"] .= -0.23
    z[lab .== "a2"] .= -0.55
    x[lab .== "m1"] .= -0.94
    y[lab .== "m1"] .= -0.1
    z[lab .== "m1"] .= -0.3
    x[lab .== "m2"] .= 0.94
    y[lab .== "m2"] .= -0.1
    z[lab .== "m2"] .= -0.3

    # EMG electrodes (chin/neck placement)
    x[lab .== "emg1"] .= -0.7
    y[lab .== "emg1"] .= 0.7
    z[lab .== "emg1"] .= -1.1
    x[lab .== "emg2"] .= 0.7
    y[lab .== "emg2"] .= 0.7
    z[lab .== "emg2"] .= -1.1

    # EOG electrodes: vertical (VEOG) and horizontal (HEOG) eye movements
    for lbl in ("eog1", "veog1")
        x[lab .== lbl] .= -0.87
        y[lab .== lbl] .= 0.51
        z[lab .== lbl] .= -0.37
    end
    for lbl in ("eog2", "veog2", "veog")
        x[lab .== lbl] .= 0.87
        y[lab .== lbl] .= 0.51
        z[lab .== lbl] .= -0.37
    end
    for lbl in ("heog1", "leog")
        x[lab .== lbl] .= -0.64
        y[lab .== lbl] .= 0.77
        z[lab .== lbl] .= -0.04
    end
    for lbl in ("heog2", "reog", "heog")
        x[lab .== lbl] .= 0.64
        y[lab .== lbl] .= 0.77
        z[lab .== lbl] .= -0.04
    end

    # write the Cartesian coordinates back into the copied DataFrame
    locs_new[:, :loc_x] = x
    locs_new[:, :loc_y] = y
    locs_new[:, :loc_z] = z

    # derive spherical and polar coordinates from the updated Cartesian values
    locs_convert!(locs_new; from = :cart, to = :sph)
    locs_convert!(locs_new; from = :sph, to = :pol)

    # warn about any labels that had no match in the electrode lookup table
    no_match = setdiff(lab, e_labels)
    if !isempty(no_match)
        _warn(
            "Location$(_pl(length(no_match))): $(uppercase.(no_match)) could not be generated.",
        )
    end

    return locs_new
end

"""
    locs_generate!(locs)

Generate Cartesian and spherical electrode coordinates according to the 10/10 international system in-place.

Labels are matched case-insensitively. Bipolar labels (e.g. `Fp1-Fz`) are stripped to their first component before matching. Unrecognized labels are reported in a warning but left with their original (zero) coordinates.

# Arguments

- `locs::DataFrame`: channel location data; modified in-place

# Returns

- `Nothing`

# See also

`load_locs()`, `edit()`
"""
function locs_generate!(locs::DataFrame)::Nothing
    locs_tmp = locs_generate(locs)

    # copy all location columns back into the original DataFrame.
    for col in (
        :loc_radius, :loc_theta, :loc_x, :loc_y, :loc_z,
        :loc_radius_sph, :loc_theta_sph, :loc_phi_sph,
    )
        locs[:, col] = locs_tmp[:, col]
    end
    locs_tmp = nothing

    return nothing
end

"""
    locs_generate(obj)

Generate spherical coordinates according to the 10/10 system for all channels in a NEURO object.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`load_locs()`, `edit()`
"""
function locs_generate(obj::NA.NEURO)::NA.NEURO
    obj_new = deepcopy(obj)
    locs_generate!(obj_new)

    return obj_new
end

"""
    locs_generate!(obj)

Generate spherical coordinates according to the 10/10 system for all channels in a NEURO object in-place.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place

# Returns

- `Nothing`

# See also

`load_locs()`, `edit()`
"""
function locs_generate!(obj::NA.NEURO)::Nothing
    obj.locs = locs_generate(obj.locs)
    _history!(obj, "locs_generate", NamedTuple())

    return nothing
end
