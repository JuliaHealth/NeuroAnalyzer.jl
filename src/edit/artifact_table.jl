export artifact_table

"""
    artifact_table(obj; <keyword arguments>)

Numbers of the rejected epochs by the artifact that was found in them, see `epoch_reject!()`.

An epoch with several artifacts is counted in the column of each of them, so the numbers of the artifacts may add up to more than the number of rejected epochs.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object (epoched)
- `by::Symbol=:condition`: `:condition`: one row per condition or bin; `:channel`: one row per channel, e.g. to find a channel to interpolate instead of rejecting many epochs

# Returns

- `DataFrame`: `by = :condition`:
    - `condition::String`: condition or bin; with several of them the last row, `"(all)"`, contains all epochs
    - `epochs::Int64`: number of epochs, including the rejected ones
    - `rejected::Int64`, `percent::Float64`: number and percentage of the rejected epochs
    - one column (`Int64`) per artifact: the name of the method of `epoch_reject!()`, `BAD` (bad segments), `flag 1` … `flag 8` (artifact flags of imported ERPLAB datasets) and `other` (rejected epochs without a known artifact, e.g. marked in the signal plot or imported)
- `by = :channel`: the columns `channel::String`, `rejected::Int64` (number of the rejected epochs in which the channel had an artifact), `only::Int64` (number of the epochs in which it was the only channel with an artifact: these would not be rejected without this channel) and one column per method, sorted by the number of epochs; channels without artifacts are not listed

# See also

`epoch_reject()`, `bin_table()`, `study_overview()`

# Examples

```julia
epoch_reject!(e; ch = "VEOG", method = :blink)
epoch_reject!(e; ch = "eeg", method = :mwp2p, p2p_t = 150)
artifact_table(e)
artifact_table(e; by = :channel)
```
"""
function artifact_table(obj::NA.NEURO; by::Symbol = :condition)::DataFrame
    _check_var(by, [:condition, :channel], "by")
    tbl = _epochs_table(obj)
    _is_avg(obj) && (tbl = tbl[2:end, :])
    return by === :condition ? _artifacts_by_condition(tbl) : _artifacts_by_channel(tbl)
end

function _artifacts_by_condition(tbl::DataFrame)::DataFrame
    rej = Vector{Bool}(tbl[!, :reject])
    conds = _conditions(tbl)
    sel = [_in_condition(tbl, c) for c in conds]
    if length(conds) > 1
        push!(conds, "(all)")
        push!(sel, trues(DataFrames.nrow(tbl)))
    end
    df = DataFrame(
        :condition => conds,
        :epochs => count.(sel),
        :rejected => [count(s .& rej) for s in sel],
    )
    df[!, :percent] = [
        e == 0 ? 0.0 : round(100 * r / e; digits = 1) for
        (e, r) in zip(df.epochs, df.rejected)
    ]
    kinds = _artifact_kinds(tbl)
    for k in _artifact_names(kinds)
        df[!, k] = [count(i -> s[i] && k in kinds[i], eachindex(kinds)) for s in sel]
    end
    return df
end

function _artifacts_by_channel(tbl::DataFrame)::DataFrame
    # (method, channel) of the artifacts of the rejected epochs
    rej = _artifacts(tbl)[Vector{Bool}(tbl[!, :reject])]
    art = [
        [Tuple(String.(split(x, ":"; limit = 2))) for x in a if occursin(":", x)] for
        a in rej
    ]
    pairs = reduce(vcat, art; init = Tuple{String, String}[])
    ch = unique(last.(pairs))
    chs = [unique(last.(a)) for a in art]
    df = DataFrame(
        :channel => String.(ch),
        :rejected => Int64[count(x -> c in x, chs) for c in ch],
        # (artifacts without a channel, e.g. bad segments: also another reason)
        :only => Int64[
            count(x == [c] && length(a) == length(r) for (x, a, r) in zip(chs, art, rej))
            for c in ch
        ],
    )
    for m in unique(first.(pairs))
        df[!, m] = Int64[count(a -> (m, c) in a, art) for c in ch]
    end
    return sort!(df, :rejected; rev = true)
end

# ------------------------------------------------------------------------------
# artifacts of the rejected epochs: optional column `artifacts` of obj.epochs, "method:channel"
# separated by ";" ("BAD": bad segment); not used for epochs that are not rejected
# ------------------------------------------------------------------------------

_artifacts(tbl::DataFrame)::Vector{Vector{String}} =
    "artifacts" in names(tbl) ? _bins_split.(tbl[!, "artifacts"]) :
    [String[] for _ = 1:DataFrames.nrow(tbl)]

# kinds of the artifacts of each epoch: methods, "BAD", artifact flags of ERPLAB (the lower 8 bits
# of the column `flag`) or "other" (unknown); no kinds: the epoch is not rejected
function _artifact_kinds(tbl::DataFrame)::Vector{Vector{String}}
    art = _artifacts(tbl)
    flg = "flag" in names(tbl) ? tbl[!, "flag"] : fill(0, length(art))
    return map(eachindex(art)) do i
        tbl[i, :reject] || return String[]
        k = unique!(String[first(split(x, ":"; limit = 2)) for x in art[i]])
        f = flg[i]
        f isa Integer && append!(k, ["flag $b" for b = 1:8 if (f >> (b - 1)) & 1 == 1])
        return isempty(k) ? ["other"] : k
    end
end

# all kinds of artifacts: methods in the order of `_REJECT_METHODS`, then the others
function _artifact_names(kinds::Vector{Vector{String}})::Vector{String}
    k = unique(reduce(vcat, kinds; init = String[]))
    ord = [string.(_REJECT_METHODS); "BAD"; ["flag $b" for b = 1:8]; "other"]
    return sort!(k; by = x -> something(findfirst(==(x), ord), length(ord)))
end
