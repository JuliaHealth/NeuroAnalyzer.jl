export avg_combine
export avg_diff
export avg_lateral

"""
    avg_combine(objs...; <keyword arguments>)

Combine averages of several conditions or bins into a new averaged object: their mean, mean weighted by the numbers of epochs, or any weighted sum. For the difference of two averages see `avg_diff()`.

# Arguments

- `objs::NeuroAnalyzer.NEURO...`: at least 2 averaged objects (`average_epochs()`, `study_avg()`, imported averages) with the same channels, sampling rate and epoch times
- `w::Vector{<:Real}=Float64[]`: weights of the objects in the sum, e.g. `[0.5, 0.5, -1]`: the mean of the first two minus the third; empty: the mean
- `weighted::Bool=false`: if `true`, the mean is weighted by the numbers of averaged epochs, i.e. it is the average of all their epochs; not used with `w`
- `condition::String=""`: condition label of the new average; if empty, it is made of the labels of the objects, e.g. `"mean(a, b)"`

# Returns

- `NeuroAnalyzer.NEURO`: averaged object without single epochs

# Notes

- Only the averages (epoch 1) are combined, single epochs are removed. Exception: grand averages (`study_avg()`) of the same subjects: the averages of the subjects (epochs 2:end) are combined as well, so the standard errors and confidence intervals of the new object are those of the combined (e.g. difference) waves of the subjects.
- The number of averaged epochs (`obj.header.recording[:nave]`) is the number of epochs of a simple average with the same noise: `1 / sum(w .^ 2 ./ n)`, e.g. 25 for the difference of two averages of 50 epochs. It assumes that the objects have no common epochs (an event can be in several bins). For the grand averages of the same subjects it is the number of subjects; it is not set if it is not known for any of the objects.
- A channel marked as bad in any object is marked as bad. Markers are removed.

# See also

`avg_diff()`, `avg_lateral()`, `average_epochs()`, `study_avg()`

# Examples

```julia
e = epoch(eeg; bins = :all, offset = 0.2, ep_len = 1)
a = average_epochs(e; condition = "a", bl = (-0.2, 0))
b = average_epochs(e; condition = "b", bl = (-0.2, 0))
c = average_epochs(e; condition = "c", bl = (-0.2, 0))
# mean of the conditions, each with the same weight
m = avg_combine(a, b, c)
# mean of a and b minus c
d = avg_combine(a, b, c; w = [0.5, 0.5, -1], condition = "ab - c")
```
"""
function avg_combine(
    objs::NA.NEURO...;
    w::Vector{<:Real} = Float64[],
    weighted::Bool = false,
    condition::String = "",
)::NA.NEURO
    n = length(objs)
    n >= 2 || throw(ArgumentError("At least 2 objects are required."))
    _check_averages(objs)
    if !isempty(w)
        weighted && throw(ArgumentError("w and weighted cannot be used together."))
        length(w) == n ||
            throw(
                ArgumentError(
                    "The number of weights ($(length(w))) and objects ($n) must be equal.",
                ),
            )
        all(isfinite, w) && all(!iszero, w) ||
            throw(ArgumentError("The weights must be finite and different from 0."))
    end
    l = _avg_labels(objs)
    if isempty(w)
        k = ones(n)
        if weighted
            nave = _known_nave.(objs)
            any(iszero, nave) && throw(
                ArgumentError(
                    "weighted: the number of averaged epochs is not known for all objects.",
                ),
            )
            k = Float64.(collect(nave))
        end
        wn = k ./ sum(k)
        lab = "mean($(join(l, ", ")))"
    else
        wn = Float64.(w)
        # e.g. "0.5*a + 0.5*b - c"
        lab = join(
            [
            (x < 0 ? (i == 1 ? "-" : " - ") : (i == 1 ? "" : " + ")) *
            (abs(x) == 1 ? "" : "$(abs(x))*") * l[i] for (i, x) in enumerate(w)
        ],
        )
    end

    obj = _avg_sum(objs, wn, isempty(condition) ? lab : condition)
    _history!(
        obj, "avg_combine", (; w, weighted, condition);
        args = objs[2:end], note = "conditions: $(join(repr.(l), ", "))",
    )

    return obj
end

"""
    avg_diff(obj1, obj2; <keyword arguments>)

Difference wave: the average `obj1` minus the average `obj2`, e.g. of two conditions or bins, as a new averaged object. It can be used as any other average, e.g. by `plot_avg()`, `plot_topo()`, `avg_measures()`, or saved and added to a study.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: averaged object (`average_epochs()`, `study_avg()`, imported average)
- `obj2::NeuroAnalyzer.NEURO`: averaged object that is subtracted; the same channels, sampling rate and epoch times
- `condition::String=""`: condition label of the difference; if empty, it is made of the labels of the objects, e.g. `"target - standard"`

# Returns

- `NeuroAnalyzer.NEURO`: averaged object without single epochs

# Notes

- Only the averages (epoch 1) are subtracted, single epochs are removed. Exception: grand averages (`study_avg()`) of the same subjects: the averages of the subjects (epochs 2:end) are subtracted as well, so the standard errors and confidence intervals of the new object are those of the differences within the subjects.
- The number of averaged epochs (`obj.header.recording[:nave]`) is the number of epochs of a simple average with the same noise, see `avg_combine()`.
- A channel marked as bad in any object is marked as bad. Markers are removed.

# See also

`avg_combine()`, `avg_lateral()`, `average_epochs()`, `study_avg()`

# Examples

```julia
e = epoch(eeg; marker_value = ["target", "standard"], offset = 0.2, ep_len = 1)
a = average_epochs(e; condition = "target", bl = (-0.2, 0))
b = average_epochs(e; condition = "standard", bl = (-0.2, 0))
d = avg_diff(a, b)
avg_measures(d; ch = "Pz", t = (0.3, 0.6))
```
"""
function avg_diff(
    obj1::NA.NEURO,
    obj2::NA.NEURO;
    condition::String = "",
)::NA.NEURO
    objs = (obj1, obj2)
    _check_averages(objs)
    l = _avg_labels(objs)
    obj = _avg_sum(objs, [1.0, -1.0], isempty(condition) ? "$(l[1]) - $(l[2])" : condition)
    _history!(
        obj, "avg_diff", (; condition);
        args = (obj2,), note = "conditions: $(join(repr.(l), ", "))",
    )

    return obj
end

"""
    avg_lateral(obj_left, obj_right; <keyword arguments>)

Lateralized waves: contralateral minus ipsilateral signals of pairs of homologous channels, e.g. N2pc, contralateral delay activity (CDA, SPCN) or the lateralized readiness potential (LRP), from two averages: of the events on the left side (stimuli in the left visual field, movements of the left hand) and on the right side.

For each pair of channels (left and right hemisphere):

- contralateral: mean of the right channel in `obj_left` and the left channel in `obj_right`
- ipsilateral: mean of the left channel in `obj_left` and the right channel in `obj_right`

Differences between the hemispheres and between the sides that are not related to the lateralization cancel out in the contralateral − ipsilateral wave.

# Arguments

- `obj_left::NeuroAnalyzer.NEURO`: average of the events on the left side
- `obj_right::NeuroAnalyzer.NEURO`: average of the events on the right side; the same channels, sampling rate and epoch times
- `pairs::Vector{Tuple{String, String}}=Tuple{String, String}[]`: pairs of channels: `(left, right)`, e.g. `[("PO7", "PO8")]`; empty: all pairs of the EEG channels found by their names in the 10-20, 10-10 or 10-5 system (odd number: left, the next even number: right), also with a reference in the label, e.g. `"C3-A2"` and `"C4-A1"`
- `type::Symbol=:diff`: which waves:
    - `:diff`: contralateral − ipsilateral
    - `:contra`: contralateral
    - `:ipsi`: ipsilateral
- `condition::String=""`: condition label of the new average; if empty, `"contra - ipsi"`, `"contra"` or `"ipsi"`

# Returns

- `NeuroAnalyzer.NEURO`: averaged object without single epochs; its channels are the pairs, e.g. `"PO7/PO8"`

# Notes

- Both sides have the same weight, also if their numbers of epochs differ.
- The new channels have no locations: they are not measured at one site of the head.
- LRP: `obj_left` is the average of the movements of the left hand; the LRP is negative if the negativity contralateral to the responding hand is larger.
- Not available for MEG channels: the polarity of the magnetic field differs between the hemispheres.
- Grand averages (`study_avg()`) of the same subjects: the waves of the subjects (epochs 2:end) are calculated as well, see `avg_combine()`.

# See also

`avg_diff()`, `avg_combine()`, `average_epochs()`, `avg_measures()`

# References

1. Luck SJ, Hillyard SA. Spatial filtering during visual search: evidence from human electrophysiology. J Exp Psychol Hum Percept Perform. 1994;20(5):1000-1014.
2. Coles MGH. Modern mind-brain reading: psychophysiology, physiology, and cognition. Psychophysiology. 1989;26(3):251-269.

# Examples

```julia
e = epoch(eeg; marker_value = ["left", "right"], offset = 0.2, ep_len = 0.8)
l = average_epochs(e; condition = "left", bl = (-0.2, 0))
r = average_epochs(e; condition = "right", bl = (-0.2, 0))
n2pc = avg_lateral(l, r; pairs = [("PO7", "PO8")])
avg_measures(n2pc; ch = "PO7/PO8", t = (0.2, 0.3))
```
"""
function avg_lateral(
    obj_left::NA.NEURO,
    obj_right::NA.NEURO;
    pairs::Vector{Tuple{String, String}} = Tuple{String, String}[],
    type::Symbol = :diff,
    condition::String = "",
)::NA.NEURO
    _check_var(type, [:diff, :contra, :ipsi], "type")
    objs = (obj_left, obj_right)
    _check_averages(objs)
    p = isempty(pairs) ? _lateral_pairs(obj_left) : pairs
    isempty(p) && throw(
        ArgumentError("No pairs of channels found by their names; pairs must be given."),
    )
    allunique(reduce(vcat, collect.(p))) ||
        throw(ArgumentError("Each channel can be in one pair only."))
    lab = labels(obj_left)
    idx = map(p) do (l, r)
        i = [findfirst(==(x), lab) for x in (l, r)]
        any(isnothing, i) && throw(
            ArgumentError("Channel $(repr(isnothing(i[1]) ? l : r)) does not exist."),
        )
        return Tuple{Int64, Int64}(i)
    end
    ct = obj_left.header.recording[:channel_type]
    for ((l, r), (i, j)) in zip(p, idx)
        ct[i] == ct[j] ||
            throw(ArgumentError("Channels $l and $r must have the same type."))
        ct[i] in ("mag", "grad", "meg") && throw(
            ArgumentError(
                "avg_lateral() cannot be used for MEG channels ($l, $r): the polarity of the magnetic field differs between the hemispheres.",
            ),
        )
    end
    il, ir = first.(idx), last.(idx)

    # both sides with the same weight; the signals of the pairs are calculated below
    name = type === :diff ? "contra - ipsi" : string(type)
    obj = _avg_sum(objs, [0.5, 0.5], isempty(condition) ? name : condition)
    ep = 1:nepochs(obj)
    xl, xr = obj_left.data, obj_right.data
    contra = (xl[ir, :, ep] .+ xr[il, :, ep]) ./ 2
    ipsi = (xl[il, :, ep] .+ xr[ir, :, ep]) ./ 2

    # channels: header of the left channels
    rec = obj.header.recording
    bad = rec[:bad_channel][il] .| rec[:bad_channel][ir]
    _silent(() -> _select_channels!(obj, il))
    rec = obj.header.recording
    rec[:label] = ["$l/$r" for (l, r) in p]
    rec[:bad_channel] = bad
    haskey(rec, :impedance) && (rec[:impedance] = fill(NaN, length(p)))
    obj.locs = obj.locs[1:0, :]
    obj.data = type === :diff ? contra .- ipsi : type === :contra ? contra : ipsi

    _history!(
        obj, "avg_lateral", (; pairs, type, condition);
        args = (obj_right,), note = "conditions: $(join(repr.(_avg_labels(objs)), ", "))",
    )

    return obj
end

# averaged objects with the same channels, units and epoch times
function _check_averages(objs)::Nothing
    for o in objs
        _is_avg(o) || throw(
            ArgumentError(
                "All objects must be averages, see average_epochs(); got $(_datatype_label(o)).",
            ),
        )
        _check_compatible(objs[1], o)
        epoch_len(o) == epoch_len(objs[1]) && o.epoch_time ≈ objs[1].epoch_time ||
            throw(ArgumentError("The epoch times of all objects must be the same."))
        o.header.recording[:unit] == objs[1].header.recording[:unit] ||
            throw(
                ArgumentError("The units of the channels of all objects must be the same."),
            )
    end
    return nothing
end

# condition labels of averages; without a label: "average 1" etc.
_avg_labels(objs)::Vector{String} = [
    (l = string(_epochs_table(o).condition[1]); isempty(l) ? "average $k" : l) for
    (k, o) in enumerate(objs)
]

# number of averaged epochs, 0: not known
function _known_nave(obj::NA.NEURO)::Int64
    n = _nave(obj)
    return n == 1 && get(obj.header.recording, :nave, 0) != 1 && nepochs(obj) != 2 ? 0 : n
end

# weighted sum of averages; also of the averages of the subjects, if these are the same
function _avg_sum(objs, w::Vector{Float64}, condition::String)::NA.NEURO
    tbl = _epochs_table.(objs)
    src = [string.(t.source) for t in tbl]
    grand = all(s -> s[1] == "grand average", src)
    paired = grand && allequal(src) && allunique(src[1])
    grand && !paired &&
        _warn(
            "The grand averages are of different subjects: averages of the subjects are removed.",
        )
    ep = paired ? (1:nepochs(objs[1])) : 1:1

    nave = _known_nave.(objs)
    obj = _copy_shared(objs[1])
    obj.data = sum(w[k] .* o.data[:, :, ep] for (k, o) in enumerate(objs))
    _merge_headers!(obj, objs[2:end]...)
    obj.epochs = DataFrame(
        :condition => fill(condition, length(ep)),
        :source    => paired ? src[1] : [join(unique(first.(src)), ";")],
        :reject    => falses(length(ep)),
        :onset     => fill(NaN, length(ep)),
    )
    obj.markers = obj.markers[1:0, :]
    obj.time_pts, _ = _get_t(obj)
    # number of epochs of a simple average with the same noise
    if paired
        obj.header.recording[:nave] = length(ep) - 1
    elseif any(iszero, nave)
        delete!(obj.header.recording, :nave)
    else
        obj.header.recording[:nave] = max(1, round(Int64, 1 / sum(w .^ 2 ./ nave)))
    end

    return obj
end

# sites of the 10-20, 10-10 and 10-5 systems outside the midline, e.g. C3, PO8, TTP7h
const _LATERAL_SITES =
    r"^(FP|AFP|AF|AFF|F|FFT|FFC|FT|FC|FTT|FCC|T|C|TTP|CCP|TP|CP|TPP|CPP|P|PPO|PO|POO|O|OI|I|N|A|M)([1-9]\d?)(H?)$"

# the site at the other side of the head: C3 → C4, C4 → C3; other names are not changed
function _mirror_site(x::AbstractString)::String
    m = match(_LATERAL_SITES, x)
    isnothing(m) && return x
    n = parse(Int64, m[2])
    return "$(m[1])$(isodd(n) ? n + 1 : n - 1)$(m[3])"
end

# pairs of homologous channels: (left, right), e.g. (C3, C4); also with the reference in the label:
# C3-avg and C4-avg, C3-A2 and C4-A1 (or C4-A2), F3-C3 and F4-C4
function _lateral_pairs(obj::NA.NEURO)::Vector{Tuple{String, String}}
    lab = labels(obj)
    ok = in(("eeg", "csd")).(obj.header.recording[:channel_type])
    up = uppercase.(lab)
    p = Tuple{String, String}[]
    for i in findall(ok)
        x = split(up[i], "-")
        m = match(_LATERAL_SITES, x[1])
        (isnothing(m) || iseven(parse(Int64, m[2]))) && continue
        for y in (join(_mirror_site.(x), "-"), join([_mirror_site(x[1]); x[2:end]], "-"))
            j = findfirst(k -> ok[k] && up[k] == y, eachindex(lab))
            isnothing(j) && continue
            push!(p, (lab[i], lab[j]))
            break
        end
    end
    return p
end
