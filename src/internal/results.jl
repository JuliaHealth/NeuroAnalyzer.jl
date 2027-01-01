# ------------------------------------------------------------------------------
# results of the analysis functions (`NeuroAnalyzer.RESULT`): named tuples of the values with the
# channels, their locations and units

# r.p: value, if the structure has no such field
Base.getproperty(r::NA.RESULT, s::Symbol) =
    hasfield(typeof(r), s) ? getfield(r, s) : getproperty(getfield(r, :data), s)
Base.propertynames(r::NA.RESULT) =
    (keys(r.data)..., setdiff(fieldnames(typeof(r)), keys(r.data))...)

# the operations of named tuples use the values
Base.iterate(r::NA.RESULT, i::Int64 = 1) = iterate(r.data, i)
Base.length(r::NA.RESULT) = length(r.data)
Base.firstindex(r::NA.RESULT) = 1
Base.lastindex(r::NA.RESULT) = length(r.data)
Base.getindex(r::NA.RESULT, i::Union{Int64, Symbol}) = r.data[i]
Base.eltype(::Type{<:NA.RESULT}) = Any
Base.keys(r::NA.RESULT) = keys(r.data)
Base.values(r::NA.RESULT) = values(r.data)
Base.pairs(r::NA.RESULT) = pairs(r.data)
Base.haskey(r::NA.RESULT, k::Symbol) = haskey(r.data, k)
Base.merge(r::NA.RESULT, x::NamedTuple) = merge(r.data, x)
Base.merge(x::NamedTuple, r::NA.RESULT) = merge(x, r.data)
Base.NamedTuple(r::NA.RESULT) = r.data
Base.:(==)(a::NA.RESULT, b::NA.RESULT) =
    a.measure === b.measure && a.labels == b.labels && a.data == b.data
Base.isequal(a::NA.RESULT, b::NA.RESULT) =
    a.measure === b.measure && a.labels == b.labels && isequal(a.data, b.data)
Base.hash(r::NA.RESULT, h::UInt) = hash(r.measure, hash(r.labels, hash(r.data, h)))

Base.show(io::IO, r::NA.RESULT) =
    print(io, "NeuroAnalyzer.$(nameof(typeof(r))) ($(r.measure)(), $(_result_rows(r)))")

function Base.show(io::IO, ::MIME"text/plain", r::NA.RESULT)
    println(io, "NeuroAnalyzer.$(nameof(typeof(r))): $(r.measure)()")
    n = maximum(k -> length(string(k)), keys(r.data))
    for (k, v) in pairs(r.data)
        s = if v isa AbstractVector{<:Real} && length(v) > 1 && k in (:f, :frq, :t, :lags)
            "$(length(v)) values, $(round(v[1]; sigdigits = 4)) to $(round(v[end]; sigdigits = 4))" *
            (k in (:f, :frq) ? " Hz" : " s")
        elseif v isa AbstractArray
            "$(join(size(v), " × ")) $(eltype(v))"
        else
            string(v)
        end
        println(io, "  ", rpad(string(k), n), ": ", s)
    end
    l = r.labels
    print(
        io, "  $(_result_rows(r)): ",
        join(l[1:min(end, 8)], ", "), length(l) > 8 ? ", …" : "",
    )
    any(r.bad) && print(io, "\n  bad: ", join(l[r.bad], ", "))
    return nothing
end

# "3 channels", "1 pair"
function _result_rows(r::NA.RESULT)::String
    n = length(r.labels)
    return "$n $(haskey(r.header, :ch1) ? "pair" : "channel")$(_pl(n))"
end

"""
    _result(T, measure, obj, ch, data; <keyword arguments>)

Result of an analysis function of an object: the values `data` (named tuple) with the labels, types, units and locations of the channels.

# Arguments

- `T::Type{<:NeuroAnalyzer.RESULT}`: structure, e.g. `NeuroAnalyzer.SPECTRUM`
- `measure::Symbol`: name of the function
- `obj::NeuroAnalyzer.NEURO`: analyzed object
- `ch::AbstractVector{Int64}`: analyzed channels (rows of the values)
- `data::NamedTuple`: values
- other keyword arguments: settings, stored in the header

# Returns

- `T`
"""
function _result(
    T::Type{<:NA.RESULT},
    measure::Symbol,
    obj::NA.NEURO,
    ch::AbstractVector{Int64},
    data::NamedTuple;
    header...,
)
    rec = obj.header.recording
    return T(
        measure, data, labels(obj)[ch],
        Vector{String}(rec[:channel_type][ch]),
        Vector{Bool}(rec[:bad_channel][ch]),
        Vector{String}(rec[:unit][ch]),
        copy(obj.locs),
        Dict{Symbol, Any}(
            # epochs of the object (averaged objects: the average is the first one)
            :epochs => nepochs(obj),
            :averaged => _is_avg(obj),
            # first and last time point of a continuous signal
            :seg => (obj.time_pts[1], obj.time_pts[end]),
            # orientation of the MEG helmet
            :dev_head =>
                any(in(("mag", "grad")), rec[:channel_type][ch]) ?
                _dev_head(obj) : nothing,
            header...,
        ),
    )
end

# result of pairs of channels: ch1[i] of obj1 with ch2[i] of obj2
function _result(
    T::Type{<:NA.RESULT},
    measure::Symbol,
    obj1::NA.NEURO,
    ch1::AbstractVector{Int64},
    obj2::NA.NEURO,
    ch2::AbstractVector{Int64},
    data::NamedTuple;
    header...,
)
    l1, l2 = labels(obj1)[ch1], labels(obj2)[ch2]
    r = _result(T, measure, obj1, ch1, data; ch1 = l1, ch2 = l2, header...)
    bad = Vector{Bool}(r.bad .| obj2.header.recording[:bad_channel][ch2])
    return T(
        measure, data, l1 .* "–" .* l2, r.channel_type, bad, r.units, r.locs, r.header,
    )
end

# rows of the channels `ch` (names, types, a regular expression); `nothing`: all rows
function _result_ch(
    r::NA.RESULT,
    ch::Union{Nothing, String, Vector{String}, Regex},
)::Vector{Int64}
    (isnothing(ch) || ch == "all") && return collect(eachindex(r.labels))
    idx = if ch isa Regex
        findall(l -> occursin(ch, l), r.labels)
    else
        d = Int64[]
        for c in (ch isa String ? [ch] : ch)
            i = findall(l -> lowercase(l) == lowercase(c), r.labels)
            isempty(i) && (i = findall(==(lowercase(c)), r.channel_type))
            isempty(i) && throw(
                ArgumentError("$c is not in the result ($(join(r.labels, ", ")))."
                ),
            )
            append!(d, i)
        end
        unique(d)
    end
    isempty(idx) && throw(ArgumentError("No channels selected."))
    return idx
end

"""
    _result_ep(r, v, ep; <keyword arguments>)

Values of the epoch(s) to plot.

# Arguments

- `r::NeuroAnalyzer.RESULT`
- `v::AbstractArray`: values, the epochs are the last dimension
- `ep::Union{Nothing, Int64, AbstractVector{<:Integer}}`: epoch(s); `nothing`: the average of an averaged object, otherwise all epochs
- `f::Function=mean`: average of several epochs, `f(v; dims)`

# Returns

Named tuple:

- `v::Array`: values without the dimension of the epochs
- `suffix::String`: suffix of the title: the epoch(s) or the time window
"""
function _result_ep(
    r::NA.RESULT,
    v::AbstractArray,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}};
    f::Function = mean,
)
    nd = ndims(v)
    n = size(v, nd)
    avg = r.header[:averaged]
    idx = isnothing(ep) ? (avg ? [1] : collect(1:n)) : collect(Int64, vcat(ep))
    isempty(idx) && throw(ArgumentError("ep must not be empty."))
    all(in(1:n), idx) || throw(ArgumentError("ep must be in [1, $n]."))
    suffix = if n == 1 && r.header[:epochs] == 1
        _, t1, _, t2 = _convert_t(r.header[:seg]...)
        "\n[time window: $t1:$t2]"
    elseif get(r.header, :across_epochs, false)
        "\n[across $(r.header[:epochs]) epochs]"
    elseif isnothing(ep) && avg
        "\n[averaged signal]"
    elseif length(idx) == 1
        "\n[epoch: $(get(r.header, :ep, 1:n)[idx[1]])]"
    else
        "\n[average of $(length(idx)) epochs]"
    end
    x = selectdim(v, nd, idx)
    return (
        v = length(idx) == 1 ? copy(selectdim(x, nd, 1)) :
            dropdims(f(x; dims = nd); dims = nd),
        suffix = suffix,
    )
end

# powers of the epoch(s), averaged before the conversion to dB
function _result_power(r::NA.RESULT, v::AbstractArray, ep; db::Bool)
    is_db = get(r.header, :db, false)
    avg = is_db ? (x; dims) -> pow2db.(mean(db2pow.(x); dims = dims)) : mean
    x, suffix = _result_ep(r, v, ep; f = avg)
    db && !is_db && (x = pow2db.(x))
    !db && is_db && (x = db2pow.(x))
    return (v = x, suffix = suffix)
end

# mean direction of the phases
_mean_phase(x::AbstractArray; dims) = DSP.angle.(mean(Base.cis.(x); dims = dims))

# locations of the rows `idx` for the plots of channels at their locations
function _result_locs(r::NA.RESULT, idx::AbstractVector{Int64})::DataFrame
    haskey(r.header, :ch1) &&
        throw(ArgumentError("Pairs of channels have no locations."))
    return _plot_ch_locs(
        r.locs, r.labels[idx], r.channel_type[idx]; dev_head = r.header[:dev_head],
    )
end
