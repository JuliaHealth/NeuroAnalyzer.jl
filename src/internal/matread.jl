"""
    _matread(file_name)

Read a MAT-file. Texts with non-ASCII characters in files written by SciPy (e.g. EEGLAB datasets exported from Python) are stored in UTF-8, but their size is the number of characters, not bytes; `MAT.matread()` cannot read them, so the sizes are corrected in a temporary copy of the file.

# Arguments

- `file_name::String`

# Returns

- `Dict{String, Any}`: variables of the file
"""
function _matread(file_name::String)::Dict{String, Any}
    try
        return MAT.matread(file_name)
    catch e
        e isa DimensionMismatch || rethrow()
        b = _mat5_utf8(read(file_name))
        isnothing(b) && rethrow()
        tmp = tempname()
        try
            write(tmp, b)
            return MAT.matread(tmp)
        finally
            rm(tmp; force = true)
        end
    end
end

# MAT-file (v5, little-endian) with uncompressed variables and corrected sizes of UTF-8 texts;
# `nothing` if there is nothing to correct
function _mat5_utf8(b::Vector{UInt8})::Union{Nothing, Vector{UInt8}}
    length(b) > 128 && b[127:128] == codeunits("IM") || return nothing
    out = b[1:128]
    n = 0
    o = 128
    while o + 8 <= length(b)
        t = _mat5_tag(b, o)
        t.stop <= length(b) || return nothing
        # 15: compressed variable
        x =
            t.type == 15 ?
            transcode(CodecZlib.ZlibDecompressor, b[(t.start + 1):(t.stop)]) :
            b[(o + 1):(t.next)]
        n += _mat5_utf8!(x, 0, length(x))
        append!(out, x)
        # compressed variables are not padded
        o = t.type == 15 ? t.stop : t.next
    end
    return n > 0 ? out : nothing
end

# tag of the element at the offset `o`: type and offsets of its data (start, stop) and of the next
# element; elements of up to 4 bytes: the size and the data are in the tag
function _mat5_tag(x::Vector{UInt8}, o::Int64)::NamedTuple
    u32(k) = Int64(ltoh(only(reinterpret(UInt32, x[(k + 1):(k + 4)]))))
    t = u32(o)
    if t >> 16 != 0
        return (; type = t & 0xffff, start = o + 4, stop = o + 4 + t >> 16, next = o + 8)
    end
    n = u32(o + 4)
    return (; type = t, start = o + 8, stop = o + 8 + n, next = o + 8 + 8 * cld(n, 8))
end

# correct the sizes of the UTF-8 texts in the elements from the offset `o` to `stop`: number of
# corrected texts
function _mat5_utf8!(x::Vector{UInt8}, o::Int64, stop::Int64)::Int64
    n = 0
    while o + 8 <= stop
        t = _mat5_tag(x, o)
        # 14: array: flags (the first byte is the class; 4: text), size, name, data
        if t.type == 14 && t.stop > t.start
            flags = _mat5_tag(x, t.start)
            if x[flags.start + 1] == 4
                dims = _mat5_tag(x, flags.next)
                data = _mat5_tag(x, _mat5_tag(x, dims.next).next)
                d = reinterpret(Int32, view(x, (dims.start + 1):(dims.stop)))
                len = data.stop - data.start
                # 16: UTF-8
                if data.type == 16 && prod(Int64.(ltoh.(d))) != len
                    d .= htol(Int32(1))
                    d[2] = htol(Int32(len))
                    n += 1
                end
            else
                n += _mat5_utf8!(x, t.start, t.stop)
            end
        end
        o = t.next
    end
    return n
end
