export equalize_channels
export equalize_channels!

"""
    equalize_channels(obj1, obj2, objs...)

Return copies of the objects with the same channels: only the channels shared by all objects, in the order and with the labels of the first object; the other channels are deleted.

Channels are matched by label (exactly or, if there is no exact match, ignoring case) and must have the same type in all objects.

Use it before `append_epochs()` or `join_epochs()`, or for the recordings of a study.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: the first object: its channel order and labels are used for all objects
- `obj2::NeuroAnalyzer.NEURO`: the second object
- `objs::NeuroAnalyzer.NEURO...`: further objects (a vector of objects: `equalize_channels(objs...)`)

# Returns

- `Vector{NeuroAnalyzer.NEURO}`: output NEURO objects, in the order of the arguments

# Notes

- The objects may differ in data type, sampling rate and length. The signals are not converted: a warning is shown if the units of a channel differ.
- Channels marked as bad are treated as the other channels and stay marked in their object.
- For NIRS objects, the intensity and OD channels of an optode pair are kept only if all their wavelengths are shared.
- In the history, the changes are recorded as `reorder_channels()` and `add_labels()`.

# See also

`keep_channel()`, `reorder_channels()`, `append_epochs()`, `join_epochs()`; `study_interpolate!()` to add and interpolate missing EEG channels instead

# Examples

```julia
e1, e2 = equalize_channels(e1, e2)
e = append_epochs(e1, e2)
```
"""
function equalize_channels(
    obj1::NA.NEURO,
    obj2::NA.NEURO,
    objs::NA.NEURO...,
)::Vector{NA.NEURO}
    src = NA.NEURO[obj1, obj2, objs...]
    out = NA.NEURO[_copy_shared(o) for o in src]
    equalize_channels!(out...)

    return NA.NEURO[_own_data!(n, o) for (n, o) in zip(out, src)]
end

"""
    equalize_channels!(obj1, obj2, objs...)

Keep in-place only the channels shared by all objects, in the order and with the labels of the first object; the other channels are deleted.

Channels are matched by label (exactly or, if there is no exact match, ignoring case) and must have the same type in all objects.

Use it before `append_epochs()` or `join_epochs()`, or for the recordings of a study.

# Arguments

- `obj1::NeuroAnalyzer.NEURO`: the first object: its channel order and labels are used for all objects; modified in-place
- `obj2::NeuroAnalyzer.NEURO`: the second object; modified in-place
- `objs::NeuroAnalyzer.NEURO...`: further objects; modified in-place (a vector of objects: `equalize_channels!(objs...)`)

# Returns

- `Nothing`

# Notes

- The objects may differ in data type, sampling rate and length. The signals are not converted: a warning is shown if the units of a channel differ.
- Channels marked as bad are treated as the other channels and stay marked in their object.
- For NIRS objects, the intensity and OD channels of an optode pair are kept only if all their wavelengths are shared.
- In the history, the changes are recorded as `reorder_channels()` and `add_labels()`.

# See also

`keep_channel()`, `reorder_channels()`, `append_epochs()`, `join_epochs()`; `study_interpolate!()` to add and interpolate missing EEG channels instead

# Examples

```julia
equalize_channels!(e1, e2)
append_epochs!(e1, e2)
```
"""
function equalize_channels!(
    obj1::NA.NEURO,
    obj2::NA.NEURO,
    objs::NA.NEURO...,
)::Nothing
    all_objs = NA.NEURO[obj1, obj2, objs...]
    # all checks are done before any object is modified
    idx = _shared_channels(all_objs)
    lbl = labels(obj1)[idx[1]]

    for (k, o) in enumerate(all_objs)
        l = labels(o)
        l == lbl && continue
        n_del = length(l) - length(lbl)
        n_del > 0 && _info("Object $k: $n_del of $(length(l)) channels deleted")
        order = l[idx[k]]
        l == order || reorder_channels!(o; order = order, keep_rest = false)
        order == lbl || add_labels!(o; clabels = lbl)
    end

    return nothing
end

# indices of the channels shared by all objects (one vector for each object, in the channel
# order of the first object)
function _shared_channels(objs::Vector{NA.NEURO})::Vector{Vector{Int64}}
    lbl = labels.(objs)
    for (k, l) in enumerate(lbl)
        allunique(l) || throw(ArgumentError("Object $k has duplicated channel labels."))
    end

    # channel of each object for each channel of the first object (0: not found)
    m = zeros(Int64, length(lbl[1]), length(objs))
    m[:, 1] = eachindex(lbl[1])
    for k = 2:length(objs)
        l = lbl[k]
        # ignoring case: only labels without an exact match
        rest = findall(!in(Set(lbl[1])), l)
        for (i, x) in enumerate(lbl[1])
            j = findfirst(==(x), l)
            if isnothing(j)
                c = Base.filter(r -> lowercase(l[r]) == lowercase(x), rest)
                length(c) > 1 && throw(
                    ArgumentError(
                        "Label $x matches several channels of object $k: $(l[c]).",
                    ),
                )
                j = isempty(c) ? 0 : c[1]
            end
            j > 0 && j in view(m, 1:(i - 1), k) &&
                throw(
                    ArgumentError(
                        "Channel $(l[j]) of object $k matches several channels of object 1.",
                    ),
                )
            m[i, k] = j
        end
    end
    m = m[[all(>(0), r) for r in eachrow(m)], :]

    # NIRS: an intensity or OD channel is deleted together with the other wavelengths of
    # its optode pair (see _delete_channel!()), so these are not shared either
    n = -1
    while size(m, 1) != n
        n = size(m, 1)
        for (k, o) in enumerate(objs)
            _nirs_n_opt(o.header.recording) > 0 || continue
            del = setdiff(1:length(lbl[k]), m[:, k])
            del = _silent(() -> _nirs_pair_wl(o, del; msg = "Also deleting"))
            m = m[.!in(Set(del)).(m[:, k]), :]
        end
    end
    isempty(m) && throw(ArgumentError("The objects have no channels in common."))

    # types and units
    for (field, what) in ((:channel_type, "types"), (:unit, "units"))
        v = [objs[k].header.recording[field][m[i, k]] for i in axes(m, 1), k in axes(m, 2)]
        differ = lbl[1][m[[!allequal(r) for r in eachrow(v)], 1]]
        isempty(differ) && continue
        field === :unit ?
        _warn("The $what of the channels differ between the objects: $differ.") :
        throw(
            ArgumentError(
                "The $what of the channels differ between the objects: $differ; use set_channel_type() or delete_channel().",
            ),
        )
    end

    return [m[:, k] for k in axes(m, 2)]
end
