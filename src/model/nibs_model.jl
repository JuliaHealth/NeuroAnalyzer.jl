export nibs_model

"""
    nibs_model(m)

Create a model of TES stimulation for a montage.

The electric potential at every electrode of the standard 10-10 (47 channels) cap is the superposition of the contributions of all electrodes of the montage, `k × I / (r + 1)` (`k = 1`, `I`: current of the electrode in mA, `r`: distance from the electrode in the plane of the cap); high-definition montages (several anodes or cathodes) are supported. It is plotted as a topographical map. The electrodes are placed by their labels (positions of the cap); electrode sizes and coordinates are not used.

# Arguments

- `m::NeuroAnalyzer.NIBSMONTAGE`: TES montage (`nibs_montage()`), labels of the 10-10 system, e.g. `nibs_montage(; anode = "F3", cathode = "Fp2", current = 2)`

# Returns

- `GLMakie.Figure`

# Notes

This is a very initial version, simplified model - just superficial spread of the electric field.

# To do

Model spread of electric field at the cortical surface - reduce charge for skull resistance.
"""
function nibs_model(m::NeuroAnalyzer.NIBSMONTAGE)::GLMakie.Figure
    _wip()

    # validate
    m.type === :tes || throw(ArgumentError("m must be a TES montage."))
    el = m.elements

    # the field model below uses distances in unit-sphere units
    locs = locs_normalize(
        import_locs(joinpath(NeuroAnalyzer._PATH, "locs", "standard-10-10-cap47.ced")),
    )
    clabels = String.(locs[!, :label])
    ch_n = length(clabels)

    # cap position of each electrode
    el_ch = [findfirst(==(lowercase(l)), lowercase.(clabels)) for l in el.label]
    for (l, c) in zip(el.label, el_ch)
        isnothing(c) && throw(ArgumentError("Electrode location $l not found in the 10-10 cap."))
    end
    allunique(el_ch) || throw(ArgumentError("Electrodes must be at different locations."))

    loc_x = locs[!, :loc_x]
    loc_y = locs[!, :loc_y]

    # kₑ = 8.988 * 10^9 # for air / vacuum
    kₑ = 1

    # superposition of the electrodes; distance +1: finite at the electrode itself
    E = zeros(ch_n)
    for (c, i) in zip(el_ch, el.current)
        r = [hypot(loc_x[idx] - loc_x[c], loc_y[idx] - loc_y[c]) for idx = 1:ch_n] .+ 1
        E .+= (kₑ * i) ./ r
    end
    E[el_ch] .= el.current

    # EEG-type object holding the potential as a constant 2-sample signal
    obj = create_object(; data_type = "eeg")
    create_data!(obj; data = reshape(repeat(E, 1, 2), ch_n, 2, 1), fs = 1, type = "eeg")
    obj.header.recording[:label] = clabels
    obj.locs = locs

    an = el.label[el.current .> 0]
    ca = el.label[el.current .< 0]
    return plot_topo(
        obj;
        ch = "eeg",
        tpos = 0,
        title = "TES model: $(join(an, ", ")) (+) / $(join(ca, ", ")) (−)",
        nmethod = :none,
    )
end
