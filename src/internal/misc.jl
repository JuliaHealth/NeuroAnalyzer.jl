"""
    _pl(x)

Return `"s"` if `x` represents a plural quantity, otherwise `""`.

Accepts a range/vector (plural when length > 1).
"""
_pl(x::Union{AbstractRange, AbstractVector})::String = length(x) > 1 ? "s" : ""

"""
    _pl(x)

Return `"s"` if `x` represents a plural quantity, otherwise `""`.

Accepts a scalar Real (plural when > 1).
"""
_pl(x::Real)::String = x > 1 ? "s" : ""

"""
    _get_range(s)

Return the peak-to-peak range of `s` (i.e. `rng(s)`), rounded to 0 decimal places.
"""
_get_range(s::Union{AbstractVector, AbstractArray})::Float64 = round(rng(s); digits = 0)

"""
    _c(n)

Return `collect(1:n)` as a `Vector{Int64}`.
"""
_c(n::Integer)::Vector{Int64} = collect(1:n)

"""
    _tuple_max(t)

Return a symmetric tuple `(-m, m)` where `m = max(|t[1]|, |t[2]|)`.

Useful for building balanced y-axis limits.
"""
function _tuple_max(t::Tuple{Real, Real})::Tuple{Real, Real}
    m = max(abs(t[1]), abs(t[2]))
    return (-m, m)
end

"""
    _n2v(s)

Wrap a scalar number in a single-element vector, or return the vector unchanged.
"""
function _n2v(
    s::Union{<:Number, Vector{<:Number}, AbstractUnitRange{Int64}},
)::Vector{<:Number}
    s isa AbstractUnitRange{Int64} && return collect(s)
    return s isa Number ? [s] : s
end
"""
    _v2s(v)

Concatenate all strings in `v` into a single `String`.
"""
_v2s(v::Vector{String})::String = Base.join(v)

"""
    _v2s(x)

Convert a numeric vector to a comma-separated `String` (e.g. `[1, 2, 3]` → `"1, 2, 3"`).
"""
_v2s(x::Vector{<:Number})::String = Base.join(string.(x), ", ")

"""
    _copy_lt2ut(m)

Mirror the lower triangle of a symmetric matrix (or batch of matrices) to the upper triangle, producing a fully symmetric result.

For a 2-D matrix returns a new matrix `m + m' - diag(m)`.

For a 3-D array operates in-place on each slice along the third dimension.

# Notes

The 2-D method returns a new array while the 3-D method mutates the input. This asymmetry is a known limitation; use `copy(m)` before calling if in-place behaviour is undesirable for the 3-D case.
"""
function _copy_lt2ut(m::AbstractArray)::AbstractArray
    ndims(m) == 2 && return _add_transpose!(copy(m))
    Threads.@threads for ep_idx in axes(m, 3)
        _add_transpose!(@view(m[:, :, ep_idx]))
    end
    return m
end

# m + m' - diagm(diag(m)) in place
function _add_transpose!(m::AbstractMatrix)::AbstractMatrix
    size(m, 1) == size(m, 2) || throw(DimensionMismatch("m must be a square matrix."))
    @inbounds for j in axes(m, 2)
        m[j, j] = m[j, j] + conj(m[j, j]) - m[j, j]
        for i = (j + 1):size(m, 1)
            l, u = m[i, j], m[j, i]
            m[i, j] = l + conj(u)
            m[j, i] = u + conj(l)
        end
    end
    return m
end

"""
    _tlength(t)

Return the number of integer steps from `t[1]` to `t[2]` inclusive.
"""
function _tlength(t::Tuple{Real, Real})::Int64
    t[1] <= t[2] || throw(ArgumentError("Incorrect order of elements."))
    return length(t[1]:1:t[2])
end

"""
    _s2i(s)

Parse a string representation of an integer or integer range/list into `Int64` or `Vector{Int64}`.

Supported formats:
- `"3"` → `3`
- `"1:5"` → `[1, 2, 3, 4, 5]`
- `"1,3,7"` or `"[1,3,7]"` → `[1, 3, 7]`

Throws if the string does not match any recognized format.
"""
function _s2i(s::String)::Union{Int64, Vector{Int64}}
    s = replace(s, " " => "", "[" => "", "]" => "")
    if occursin(":", s)
        parts = split(s, ":")
        return collect(parse(Int64, parts[1]):parse(Int64, parts[2]))
    elseif occursin(",", s)
        return parse.(Int64, split(s, ","))
    elseif _check_sint(s)
        return parse(Int64, s)
    else
        throw(ArgumentError("Cannot parse \"$s\" as an integer or integer range/list."))
    end
end

"""
    _i2s(s)

Convert an integer, vector of integers, or range to a comma-separated `String`.
"""
function _i2s(s::Union{Int64, Vector{Int64}, AbstractUnitRange{Int64}})::String
    s_str = string(collect(s))
    return replace(s_str, "[" => "", "]" => "")
end

"""
    _s2tf(s)

Parse a string of the form `"(f1, f2)"` into a `Tuple{Float64, Float64}`.
"""
function _s2tf(s::String)::Tuple{Float64, Float64}
    s = replace(s, " " => "", "(" => "", ")" => "")
    parts = split(s, ",")
    return (parse(Float64, parts[1]), parse(Float64, parts[2]))
end

"""
    _s2ti(s)

Parse a string of the form `"(i1, i2)"` into a `Tuple{Int64, Int64}`.
"""
function _s2ti(s::String)::Tuple{Int64, Int64}
    s = replace(s, " " => "", "(" => "", ")" => "")
    parts = split(s, ",")
    return (parse(Int64, parts[1]), parse(Int64, parts[2]))
end

# name of the reference that is the same in the labels of all channels, e.g. "ref" ("Fp1-REF")
function _common_ref_name(ref::AbstractString)::String
    r = lowercase(ref)
    r in ("avg", "av", "ave", "ar", "car", "average") && return "average"
    r in ("le", "a1a2", "a1+a2") && return "auricular (linked)"
    r in ("lm", "m1m2", "m1+m2") && return "mastoid (linked)"
    r == "a" && return "common (A)"
    r == "m" && return "common (M)"
    # an electrode
    occursin(r"^[a-z]{1,3}(\d{1,2}|z)$", r) && return "common ($ref)"
    return "common"
end

"""
    _detect_montage(clabels, ch_type, data_type)

Infer the reference of the recording from the channel labels, e.g. `"Fp1-A1"`, `"EEG Fp1-REF"`.

# Arguments

- `clabels::AbstractVector{<:AbstractString}`: all channel labels, as in the file: `_clean_labels()` removes the reference
- `ch_type::Vector{String}`: corresponding channel type strings
- `data_type::String`: the data type to inspect (e.g. `"eeg"`)

# Returns

- `String`: `"common (A1)"` (the reference electrode), `"common"` (unknown electrode), `"average"`, `"auricular (linked)"`, `"mastoid (linked)"`, `"auricular (A1, A2)"` or `"mastoid (M1, M2)"` (each channel has one of them), `"bipolar"`, or `"physical"` (no reference in the labels)
"""
function _detect_montage(
    clabels::AbstractVector{<:AbstractString},
    ch_type::Vector{String},
    data_type::String,
)::String
    target = [
        replace(strip(l), r"^(EEG|EDF|BDF)[\s_-]+"i => "", r"\.+$" => "") for
        l in clabels[ch_type .== data_type]
    ]
    # no channels of this type: nothing to infer
    isempty(target) && return "physical"

    # "label-ref" or paired labels "label1num1label2num2"
    for p in (r"^(.+)-(.+)$", r"^([a-z]+\d{1,2})([a-z]+\d+)$"i)
        m = match.(p, target)
        any(isnothing, m) && continue
        refs = [String(strip(x[2])) for x in m]
        r = unique(lowercase.(refs))
        length(r) == 1 && return _common_ref_name(refs[1])
        issubset(r, ("a1", "a2", "a1a2")) && return "auricular (A1, A2)"
        issubset(r, ("m1", "m2", "m1m2")) && return "mastoid (M1, M2)"
        return "bipolar"
    end

    return "physical"
end

"""
    _fread(fid, n, t)

Read `n` values of type `t` from an open IO stream `fid`, returning the result as `Int64`, `Float64`, or `Vector{Int64}`.

# Type symbols

| Symbol   | Meaning                          |
|----------|----------------------------------|
| `:s`     | string of `n` bytes (→ `Vector`) |
| `:c`     | single byte character            |
| `:l`     | 32-bit signed integer            |
| `:ul`    | 32-bit unsigned integer          |
| `:ui8`   | 8-bit unsigned integer           |
| `:ui16`  | 16-bit unsigned integer          |
| `:ui32`  | 32-bit unsigned integer          |
| `:ui64`  | 64-bit unsigned integer          |
| `:i`     | 32-bit signed integer            |
| `:i8`    | 8-bit signed integer             |
| `:i16`   | 16-bit signed integer            |
| `:i32`   | 32-bit signed integer            |
| `:i64`   | 64-bit signed integer            |
| `:f16`   | 16-bit float                     |
| `:f32`   | 32-bit float                     |
| `:f64`   | 64-bit float                     |
"""
function _fread(fid, n::Int64, t::Symbol)::Union{Int64, Float64, Vector{Int64}}
    (n > 1 && t === :c) && (t = :s)

    # compute byte count
    nbytes = if t in (:s, :c, :ui8, :i8)
        n
    elseif t in (:ui16, :i16, :f16)
        n * 2
    elseif t in (:l, :ul, :ui32, :i, :i32, :f32)
        n * 4
    elseif t in (:ui64, :i64, :f64)
        n * 8
    else
        throw(ArgumentError("Unknown type symbol :$t"))
    end

    header = zeros(UInt8, nbytes)
    readbytes!(fid, header, nbytes)

    # decode and return
    t === :s && return Int64.(map(ltoh, reinterpret(UInt8, header)))
    t === :c && return Int64(map(ltoh, reinterpret(UInt8, header))[1])
    t === :l && return Int64(map(ltoh, reinterpret(Int32, header))[1])
    t === :ul && return Int64(map(ltoh, reinterpret(UInt32, header))[1])
    t === :ui8 && return Int64(map(ltoh, reinterpret(UInt8, header))[1])
    t === :ui16 && return Int64(map(ltoh, reinterpret(UInt16, header))[1])
    t === :ui32 && return Int64(map(ltoh, reinterpret(UInt32, header))[1])
    t === :ui64 && return Int64(map(ltoh, reinterpret(UInt64, header))[1])
    t === :i && return Int64(map(ltoh, reinterpret(Int32, header))[1])
    t === :i8 && return Int64(map(ltoh, reinterpret(Int8, header))[1])
    t === :i16 && return Int64(map(ltoh, reinterpret(Int16, header))[1])
    t === :i32 && return Int64(map(ltoh, reinterpret(Int32, header))[1])
    t === :i64 && return Int64(map(ltoh, reinterpret(Int64, header))[1])
    t === :f16 && return Float64(map(ltoh, reinterpret(Float16, header))[1])
    t === :f32 && return Float64(map(ltoh, reinterpret(Float32, header))[1])
    return Float64(map(ltoh, reinterpret(Float64, header))[1])
end

"""
    _vint2str(x)

Convert a vector of integer code points to a `String`, stripping null characters.
"""
function _vint2str(x::Vector{Int64})::String
    # remove NULs first, so that whitespace before NUL padding is also stripped
    return strip(replace(String(Char.(x)), "\0" => ""))
end

"""
    _swap(x, y)

Return `(y, x)` — swap two values.
"""
_swap(x, y) = (y, x)

"""
    _veqlen(s1, s2)

Pad the shorter of two vectors with trailing zeros so both have equal length.

Returns `(s1, s2)` with the shorter one zero-padded.
"""
function _veqlen(
    s1::AbstractVector,
    s2::AbstractVector,
)::Tuple{AbstractVector, AbstractVector}
    if length(s1) > length(s2)
        return s1, pad0(s2, length(s1) - length(s2))
    elseif length(s2) > length(s1)
        return pad0(s1, length(s2) - length(s1)), s2
    else
        return s1, s2
    end
end

"""
    _fmem()

Return the amount of free system memory in megabytes.
"""
_fmem()::Float64 = Sys.free_memory() / 2^20

"""
    _sample_blocks(n, ep_n; min_len = 4096)

Split the samples `1:n` of an epoch into contiguous blocks, so that blocks × epochs gives at least as many tasks as there are threads. Loops over `(block, epoch)` then run in parallel also for continuous (single-epoch) data; for operations that are independent across samples (e.g. re-referencing), the result does not depend on the blocks. Blocks are at least `min_len` samples long (a single block for short epochs).

# Returns

- `Vector{UnitRange{Int64}}`
"""
function _sample_blocks(
    n::Int64,
    ep_n::Int64;
    min_len::Int64 = 4096,
)::Vector{UnitRange{Int64}}
    nb = clamp(cld(Threads.nthreads(), max(ep_n, 1)), 1, max(1, n ÷ min_len))
    len = cld(n, nb)
    return [i:min(i + len - 1, n) for i = 1:len:n]
end

"""
    _tmap(f, n; threaded = true)

Return `[f(i) for i in 1:n]`, evaluated in parallel tasks if `threaded` is `true` and more than one thread is available. Used for per-channel computations when there are too few epochs to parallelize over (e.g. continuous data); `f(i)` must not write to shared state.
"""
function _tmap(f, n::Int64; threaded::Bool = true)::Vector
    (threaded && n > 1 && Threads.nthreads() > 1) || return [f(i) for i = 1:n]
    tasks = [Threads.@spawn f(i) for i = 1:n]
    return [fetch(t) for t in tasks]
end

"""
    _imported(obj; <keyword arguments>)

Print the summary of an imported recording: data type, channels × samples × epochs and duration.

# Arguments

- `obj::NeuroAnalyzer.NEURO`
- `source::String=""`: part of the file the recording was read from (e.g. path of an NWB series)

# Returns

- `Nothing`
"""
function _imported(obj::NA.NEURO; source::String = "")::Nothing
    _info(
        "Imported: " *
        _datatype_label(obj) *
        " ($(nchannels(obj)) × $(epoch_len(obj)) × $(nepochs(obj)); $(round(obj.time_pts[end], digits = 2)) s)" *
        (isempty(source) ? "" : " from $source"),
    )
    return nothing
end

"""
    _copy_shared(obj)

Copy of an object that shares the signal data (`data`) with `obj`, for functions that replace the data with a new array: the data are not copied only to be discarded. The caller must not modify `data` in place, and must return the object through `_own_data!()` if the data may not have been replaced.
"""
_copy_shared(obj::NA.NEURO)::NA.NEURO =
    Base.deepcopy_internal(obj, IdDict{Any, Any}(obj.data => obj.data))

# copy the data of `obj_new` if they are still shared with `obj`
function _own_data!(obj_new::NA.NEURO, obj::NA.NEURO)::NA.NEURO
    obj_new.data === obj.data && (obj_new.data = copy(obj.data))
    return obj_new
end

"""
    _line_ranges(s)

Bytes of the lines of a text, without the ends of the lines; blank lines are skipped.
"""
function _line_ranges(s::String)::Vector{UnitRange{Int64}}
    b = codeunits(s)
    n = length(b)
    r = UnitRange{Int64}[]
    i = 1
    while i <= n
        j = something(findnext(==(UInt8('\n')), b, i), n + 1)
        k = j - 1
        k >= i && b[k] == UInt8('\r') && (k -= 1)
        # (codes up to 0x20: spaces, tabs and control characters)
        any(>(0x20), view(b, i:k)) && push!(r, i:k)
        i = j + 1
    end
    return r
end

"""
    _parse_numbers!(x, s, r, delim)

Parse the numbers in the bytes `r` of the text `s`, separated by `delim`, into `x` (without allocating a string for each number).

# Returns

- `Bool`: `false` if the text does not contain exactly `length(x)` numbers (`x` may be partially filled)
"""
function _parse_numbers!(
    x::AbstractVector{Float64},
    s::String,
    r::UnitRange{Int64},
    delim::UInt8,
)::Bool
    b = codeunits(s)
    i = first(r)
    for n in eachindex(x)
        i <= last(r) || return false
        j = i
        while j <= last(r) && b[j] != delim
            j += 1
        end
        # empty field, or not a number (not ASCII)
        (j > i && b[j - 1] < 0x80) || return false
        v = tryparse(Float64, SubString(s, i, j - 1))
        isnothing(v) && return false
        x[n] = v
        # the last field ends at the end of the text, the others at a delimiter
        (n == lastindex(x)) == (j > last(r)) || return false
        i = j + 1
    end
    return true
end

# Legendre polynomials P₀(x) … Pₙ(x) (row k + 1: degree k)
function _legendre_all(x::AbstractVector{<:Real}, n::Int64)::Matrix{Float64}
    P = ones(n + 1, length(x))
    n >= 1 && (P[2, :] .= x)
    for k = 1:(n - 1)
        @. P[k + 2, :] = ((2k + 1) * x * P[k + 1, :] - k * P[k, :]) / (k + 1)
    end
    return P
end

# integral of y(x) by the trapezoidal rule
function _trapz(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})::Float64
    length(x) == length(y) || throw(ArgumentError("x and y must have the same length."))
    s = 0.0
    for idx = 1:(length(x) - 1)
        s += (x[idx + 1] - x[idx]) * (y[idx] + y[idx + 1]) / 2
    end
    return s
end
# integral of y(x) between the limits `lim`, which may lie between the points of `x` (increasing):
# y is linear between the points; limits outside of `x` are moved to its first or last point
function _trapz(
    x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, lim::Tuple{Real, Real},
)::Float64
    length(x) == length(y) || throw(ArgumentError("x and y must have the same length."))
    s = 0.0
    for idx = 1:(length(x) - 1)
        x1, x2 = x[idx], x[idx + 1]
        a, b = max(x1, lim[1]), min(x2, lim[2])
        a < b || continue
        d = (y[idx + 1] - y[idx]) / (x2 - x1)
        s += (b - a) * (y[idx] + d * ((a + b) / 2 - x1))
    end
    return s
end
