# ------------------------------------------------------------------------------
# range / bound predicates
# ------------------------------------------------------------------------------

"""Return `true` if `x ∈ [r[1], r[2]]` (closed interval)."""
_in(x::Real, r::Tuple{Real, Real})::Bool = x >= r[1] && x <= r[2]

"""Return `true` if `x ∈ (r[1], r[2])` (open interval)."""
_bin(x::Real, r::Tuple{Real, Real})::Bool = x > r[1] && x < r[2]

"""Assert that `x ∈ [r[1], r[2]]`; throw with `v` in the message if not."""
function _in(x::Real, r::Tuple{Real, Real}, v::String)::Nothing
    x >= r[1] || throw(ArgumentError("$v must be ≥ $(r[1])."))
    x <= r[2] || throw(ArgumentError("$v must be ≤ $(r[2])."))
    return nothing
end

"""Assert that `x ∈ (r[1], r[2])`; throw with `v` in the message if not."""
function _bin(x::Real, r::Tuple{Real, Real}, v::String)::Nothing
    x > r[1] || throw(ArgumentError("$v must be > $(r[1])."))
    x < r[2] || throw(ArgumentError("$v must be < $(r[2])."))
    return nothing
end

# ------------------------------------------------------------------------------
# dimensionality checks
# ------------------------------------------------------------------------------

"""Assert that `a` is 2-dimensional."""
function _chk2d(a::AbstractArray)::Nothing
    ndims(a) == 2 ||
        throw(ArgumentError("Input array must be 2-dimensional; got $(ndims(a))."))
    return nothing
end

"""Assert that `a` is 3-dimensional."""
function _chk3d(a::AbstractArray)::Nothing
    ndims(a) == 3 ||
        throw(ArgumentError("Input array must be 3-dimensional; got $(ndims(a))."))
    return nothing
end

"""Assert that `a` is 4-dimensional."""
function _chk4d(a::AbstractArray)::Nothing
    ndims(a) == 4 ||
        throw(ArgumentError("Input array must be 4-dimensional; got $(ndims(a))."))
    return nothing
end

# ------------------------------------------------------------------------------
# Tuple validation
# ------------------------------------------------------------------------------

"""
Assert that tuple `t` contains two values in strict ascending order and lies within the reference range `r`. The `type` argument selects the bound type: `:in` (closed) or `:bin` (open).
"""
function _check_tuple(
    t::Tuple{Real, Real},
    r::Tuple{Real, Real},
    name::Union{Nothing, String} = nothing,
    type::Symbol = :in,
)::Nothing
    _check_var(type, [:in, :bin], "type")
    label = isnothing(name) ? "Tuple" : name
    t[1] < t[2] ||
        throw(ArgumentError("$label must contain two strictly ascending values."))
    if r != t
        if type === :bin
            (t[1] > r[1] && t[2] < r[2]) ||
                throw(ArgumentError("$label must be in ($(r[1]), $(r[2]))."))
        else
            (t[1] >= r[1] && t[2] <= r[2]) ||
                throw(ArgumentError("$label must be in [$(r[1]), $(r[2])]."))
        end
    end
    return nothing
end

# ------------------------------------------------------------------------------
# channel checks
# ------------------------------------------------------------------------------

"""Assert that all integer channel indices in `ch` are within `[1, size(s, 1)]`."""
function _check_channels(
    s::AbstractArray,
    ch::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}},
)::Nothing
    ch = _n2v(ch)
    n = size(s, 1)
    for ch_idx in ch
        (1 <= ch_idx <= n) || throw(ArgumentError("ch must be in [1, $n], got $ch_idx."))
    end
    return nothing
end

"""Assert that all channel names in `ch` exist in the object."""
function _check_channels(
    obj::NA.NEURO,
    ch::Union{String, Vector{String}, Regex},
)::Nothing
    _check_channels(get_channel(obj; type = :all), ch)
    return nothing
end

"""Assert that all channel names in `ch` exist among channels of `type`."""
function _check_channels(
    obj::NA.NEURO,
    ch::Union{String, Vector{String}, Regex},
    type::String,
)::Nothing
    _check_channels(get_channel(obj; type = type), ch)
    return nothing
end

"""Assert that all channel name(s) in `ch` are present in `ch_ref`."""
function _check_channels(
    ch_ref::Union{String, Vector{String}},
    ch::Union{String, Vector{String}, Regex},
)::Nothing
    isa(ch_ref, String) && (ch_ref = [ch_ref])
    length(ch_ref) > 0 || throw(ArgumentError("ch_ref must not be empty."))
    # a regex is valid if it matches at least one reference label
    if ch isa Regex
        any(l -> occursin(ch, l), ch_ref) ||
            throw(ArgumentError("$ch does not match any label in ch_ref."))
        return nothing
    end
    isa(ch, String) && (ch = [ch])
    length(ch) > 0 || throw(ArgumentError("ch must not be empty."))
    for label in ch
        label in ch_ref ||
            throw(ArgumentError("$label does not match any label in ch_ref."))
    end
    return nothing
end

# ------------------------------------------------------------------------------
# epoch / segment checks
# ------------------------------------------------------------------------------

"""Assert that all epoch indices are within `[1, nepochs(obj)]` (`:all`: all epochs)."""
function _check_epochs(
    obj::NA.NEURO,
    epoch::Union{Int64, AbstractVector{<:Integer}, Symbol},
)::Nothing
    epoch isa Symbol && (_ep(obj, epoch); return nothing)
    n = nepochs(obj)
    for idx in epoch
        (1 <= idx <= n) || throw(ArgumentError("epoch must be in [1, $n], got $idx."))
    end
    return nothing
end

"""Assert that the channel pairs `ch1` and `ch2` (indices in two objects) have equal lengths."""
function _check_channels(ch1::Vector{Int64}, ch2::Vector{Int64})::Nothing
    length(ch1) == length(ch2) || throw(
        ArgumentError(
            "Lengths of ch1 ($(length(ch1))) and ch2 ($(length(ch2))) must be equal.",
        ),
    )
    return nothing
end

"""Assert that the epoch selections `ep1` and `ep2` (of two objects) have equal lengths."""
function _check_epochs(
    ep1::Union{Int64, AbstractVector{<:Integer}},
    ep2::Union{Int64, AbstractVector{<:Integer}},
)::Nothing
    length(ep1) == length(ep2) || throw(
        ArgumentError(
            "Lengths of ep1 ($(length(ep1))) and ep2 ($(length(ep2))) must be equal.",
        ),
    )
    return nothing
end

"""
Epochs of the argument `ep`: `:all` → all epochs of `obj` (`1:nepochs(obj)`); vectors and
ranges → `Vector{Int64}`; one epoch number and `nothing` unchanged.
"""
function _ep(
    obj::NA.NEURO,
    ep::Union{Nothing, Int64, AbstractVector{<:Integer}, Symbol},
)::Union{Nothing, Int64, Vector{Int64}}
    if ep isa Symbol
        ep === :all || throw(
            ArgumentError("ep must be an epoch number, a vector of epoch numbers or :all."),
        )
        return collect(1:nepochs(obj))
    end
    return ep isa AbstractVector ? collect(Int64, ep) : ep
end

"""Assert that the time segment `seg` is valid for `obj`."""
function _check_segment(obj::NA.NEURO, seg::Tuple{Real, Real})::Nothing
    _check_segment(obj, seg[1], seg[2])
    return nothing
end

"""Assert that the time segment `[from, to]` lies within `obj`'s time axis."""
function _check_segment(obj::NA.NEURO, from::Real, to::Real)::Nothing
    t0, t1 = obj.time_pts[1], obj.time_pts[end]
    to >= from ||
        throw(ArgumentError("Segment end ($to) must be ≥ than segment start ($from)."))
    from >= t0 || throw(ArgumentError("Segment start must be ≥ $t0."))
    to <= t1 || throw(ArgumentError("Segment end must be ≤ $t1."))
    return nothing
end

"""Assert that the sample-index segment `[from, to]` is valid for `signal`."""
function _check_segment(signal::AbstractVector, from::Real, to::Real)::Nothing
    n = length(signal)
    from >= 1 || throw(ArgumentError("Segment start must be ≥ 1."))
    to >= 1 || throw(ArgumentError("Segment end must be ≥ 1."))
    to >= from || throw(ArgumentError("Segment end ($to) must be ≥ segment start ($from)."))
    from <= n || throw(ArgumentError("Segment start must be ≤ $n."))
    to <= n || throw(ArgumentError("Segment end must be ≤ $n."))
    return nothing
end

# ------------------------------------------------------------------------------
# variable / symbol validation
# ------------------------------------------------------------------------------

"""
Assert that symbol `s1` is one of the allowed values `s2`, producing a human-readable error listing all valid options.
"""
function _check_var(s1::Symbol, s2::Vector{Symbol}, var::String)::Nothing
    if s1 ∉ s2
        options = Base.join([":" * string(s) for s in s2], ", ", " or ")
        throw(ArgumentError("$var must be $options."))
    end
    return nothing
end

"""
Assert that string `s1` is one of the allowed values `s2`, producing a human-readable error listing all valid options.
"""
function _check_var(s1::String, s2::Vector{String}, var::String)::Nothing
    if s1 ∉ s2
        options = Base.join(s2, ", ", " or ")
        throw(ArgumentError("$var must be $options."))
    end
    return nothing
end

# ------------------------------------------------------------------------------
# marker checks
# ------------------------------------------------------------------------------

"""Assert that `marker` is present in the `markers` vector."""
function _check_markers(markers::Vector{String}, marker::String)::Nothing
    marker in markers || throw(ArgumentError("Marker '$marker' not found."))
    return nothing
end

"""Assert that `marker` is a known marker value in `obj`."""
function _check_markers(obj::NA.NEURO, marker::String)::Nothing
    marker in unique(obj.markers[!, :value]) ||
        throw(ArgumentError("Marker '$marker' not found."))
    return nothing
end

# ------------------------------------------------------------------------------
# data-type check
# ------------------------------------------------------------------------------

"""Assert that `obj`'s data type matches `type` (String or Vector{String})."""
function _check_datatype(
    obj::NA.NEURO,
    type::Union{String, Vector{String}},
)::Nothing
    dt = datatype(obj)
    if type isa String
        dt == type || throw(
            ArgumentError(
                "This function requires a $(uppercase(type)) object; got $(uppercase(dt)).",
            ),
        )
    else
        dt in type || throw(
            ArgumentError(
                "This function requires one of $(uppercase.(type)); got $(uppercase(dt)).",
            ),
        )
    end
    return nothing
end

# ------------------------------------------------------------------------------
# String-format validation helpers
# ------------------------------------------------------------------------------

# unsigned number with an optional decimal part, e.g. "1", "1.", "1.5", ".5"
const _RE_UFLOAT = raw"(\d+\.?\d*|\.\d+)"

"""Return `true` if `s` is a valid comma-separated integer vector string, e.g. `"[1,2,3]"`."""
function _check_svec(s::String)::Bool
    s = replace(s, " " => "", "[" => "", "]" => "")
    # at least 2 non-empty integers separated by commas
    return occursin(r"^\d+(,\d+)+$", s)
end

"""Return `true` if `s` is a valid integer range string, e.g. `"1:10"` with start < end."""
function _check_srange(s::String)::Bool
    s = replace(s, " " => "")
    all(c -> c in ('0':'9'..., ':'), s) || return false
    parts = split(s, ":")
    length(parts) == 2 || return false
    all(!isempty, parts) || return false
    a, b = tryparse(Int64, parts[1]), tryparse(Int64, parts[2])
    return !isnothing(a) && !isnothing(b) && a < b
end

"""Return `true` if `s` is a valid integer 2-tuple string, e.g. `"(1,2)"`."""
function _check_stuplei(s::String)::Bool
    s = replace(s, " " => "")
    # both elements must be present, e.g. "(1,)" is rejected
    return occursin(r"^\(\d+,\d+\)$", s)
end

"""Return `true` if `s` is a valid float 2-tuple string, e.g. `"(1.5,2.0)"`."""
function _check_stuplef(s::String)::Bool
    s = replace(s, " " => "")
    # both elements must be valid numbers, e.g. "(1.,.)" is rejected
    return occursin(Regex("^\\($_RE_UFLOAT,$_RE_UFLOAT\\)\$"), s)
end

"""Return `true` if `s` consists entirely of digits and at most one decimal point, with at least one digit."""
function _check_sfloat(s::String)::Bool
    # "" and "." are rejected (they cannot be parsed as a number)
    return occursin(Regex("^$_RE_UFLOAT\$"), s)
end

"""Return `true` if `s` consists entirely of decimal digit characters."""
function _check_sint(s::String)::Bool
    return !isempty(s) && all(c -> c in '0':'9', s)
end

# check the arguments of a function with several methods, e.g. reference(): `args` are the
# arguments of each method, `name` is the name of the argument that sets the method
function _check_method_args(
    f::String,
    args::NamedTuple,
    method::Symbol,
    kwargs;
    name::String = "method",
)::Nothing
    _check_var(method, collect(keys(args)), name)
    for k in keys(kwargs)
        k in args[method] || throw(
            ArgumentError(
                "$k is not an argument of $f(obj; $name = :$method); available: $(join(args[method], ", ")).",
            ),
        )
    end
    return nothing
end
