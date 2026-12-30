# decoders of the compressed images of DICOM files (`import_dicom()`): RLE, JPEG (sequential DCT and
# lossless), JPEG-LS (own code: images of 12 and 16 bits are not read by the available packages) and
# JPEG 2000 (OpenJPEG library); images with one component; all decoders return the numbers stored in the file
# as unsigned integers, columns × rows

# compressed transfer syntaxes
const _DCM_COMPRESSED = Dict(
    "1.2.840.10008.1.2.5" => :rle,        # RLE lossless
    "1.2.840.10008.1.2.4.50" => :jpeg,    # JPEG baseline (8 bits)
    "1.2.840.10008.1.2.4.51" => :jpeg,    # JPEG extended (8 and 12 bits)
    "1.2.840.10008.1.2.4.57" => :jpeg,    # JPEG lossless
    "1.2.840.10008.1.2.4.70" => :jpeg,    # JPEG lossless, first-order prediction
    "1.2.840.10008.1.2.4.80" => :jpegls,  # JPEG-LS lossless
    "1.2.840.10008.1.2.4.81" => :jpegls,  # JPEG-LS near-lossless
    "1.2.840.10008.1.2.4.90" => :jpeg2000, # JPEG 2000 lossless
    "1.2.840.10008.1.2.4.91" => :jpeg2000, # JPEG 2000
)

# ------------------------------------------------------------------------------
# RLE
# ------------------------------------------------------------------------------

"""
    _rle_decode(b, nc, nr, nbytes)

Image of `nc` columns × `nr` rows compressed with the RLE of DICOM (PackBits): one segment per byte of the pixel, the most significant byte first.
"""
function _rle_decode(b::Vector{UInt8}, nc::Int64, nr::Int64, nbytes::Int64)::Matrix{UInt32}
    length(b) > 64 || throw(ArgumentError("RLE data are truncated"))
    u32(k) = Int64(ltoh(reinterpret(UInt32, b[(4 * k + 1):(4 * k + 4)])[1]))
    u32(0) == nbytes || throw(ArgumentError("$(u32(0)) RLE segments, expected: $nbytes"))
    x = zeros(UInt32, nc, nr)
    for s = 1:nbytes
        o = u32(s) + 1
        last_o = s == nbytes ? length(b) : min(u32(s + 1), length(b))
        k = 0
        while k < length(x)
            o < last_o || throw(ArgumentError("RLE data are truncated"))
            c = Int64(b[o])
            o += 1
            c == 128 && continue
            # c + 1 different bytes or a byte repeated 257 - c times
            n = c < 128 ? c + 1 : 257 - c
            c < 128 && o + n - 1 > last_o && throw(ArgumentError("RLE data are truncated"))
            for i = 1:min(n, length(x) - k)
                x[k + i] = (x[k + i] << 8) | b[c < 128 ? o + i - 1 : o]
            end
            k += n
            o += c < 128 ? n : 1
        end
    end
    return x
end

# ------------------------------------------------------------------------------
# JPEG and JPEG-LS: bits of the compressed data
# ------------------------------------------------------------------------------

# bits, the most significant first; the byte 0xff is followed by the byte 0x00 (JPEG) or by a byte
# with 7 bits of the data (JPEG-LS), otherwise it starts a marker (end of the data); the bits after
# the end are 0
mutable struct _JpegBits
    b::Vector{UInt8}
    o::Int64      # next byte
    buf::UInt64   # bits not used yet (the last n bits)
    n::Int64
    pad::Int64    # number of the bits in buf that are after the end of the data
    ls::Bool
    ff::Bool      # JPEG-LS: the previous byte was 0xff
end
_JpegBits(b::Vector{UInt8}, o::Int64; ls::Bool) = _JpegBits(b, o, 0, 0, 0, ls, false)

function _jpeg_fill!(s::_JpegBits)::Nothing
    b = s.b
    while s.n <= 48
        o = s.o
        c = o <= length(b) ? b[o] : 0xff
        next = o < length(b) ? b[o + 1] : 0xff
        if s.ls && s.ff && c < 0x80
            s.buf = (s.buf << 7) | c
            s.n += 7
            s.ff = false
            s.o += 1
        elseif (s.ls && s.ff) || (c == 0xff && (s.ls ? next >= 0x80 : next != 0x00))
            # marker or the end of the file
            s.buf <<= 8
            s.n += 8
            s.pad += 8
        else
            s.buf = (s.buf << 8) | c
            s.n += 8
            s.ff = s.ls && c == 0xff
            s.o += !s.ls && c == 0xff ? 2 : 1
        end
    end
    return nothing
end

# next k (≤ 32) bits without taking them
@inline function _jpeg_peek(s::_JpegBits, k::Int64)::Int64
    s.n < k && _jpeg_fill!(s)
    return Int64((s.buf >> (s.n - k)) & ((UInt64(1) << k) - 1))
end

@inline function _jpeg_skip!(s::_JpegBits, k::Int64)::Nothing
    s.n -= k
    s.n < s.pad && throw(ArgumentError("image data are truncated"))
    return nothing
end

@inline function _jpeg_bits!(s::_JpegBits, k::Int64)::Int64
    k == 0 && return 0
    v = _jpeg_peek(s, k)
    _jpeg_skip!(s, k)
    return v
end

# ------------------------------------------------------------------------------
# JPEG: header
# ------------------------------------------------------------------------------

# order of the DCT coefficients: position in the 8 × 8 block (column first)
const _JPEG_ZIGZAG = [
    1, 2, 9, 17, 10, 3, 4, 11, 18, 25, 33, 26, 19, 12, 5, 6,
    13, 20, 27, 34, 41, 49, 42, 35, 28, 21, 14, 7, 8, 15, 22, 29,
    36, 43, 50, 57, 58, 51, 44, 37, 30, 23, 16, 24, 31, 38, 45, 52,
    59, 60, 53, 46, 39, 32, 40, 47, 54, 61, 62, 55, 48, 56, 63, 64,
]

# Huffman table: code length (bits 9–16) and value (bits 1–8) for each 16 bits of the data; 0: no
# such code
function _jpeg_huffman(counts::AbstractVector{UInt8}, vals::AbstractVector{UInt8})
    t = zeros(UInt16, 65536)
    code = 0
    k = 0
    for len = 1:16
        for _ = 1:counts[len]
            k += 1
            first_i = code << (16 - len)
            last_i = first_i + (1 << (16 - len))
            last_i <= 65536 || throw(ArgumentError("invalid Huffman table"))
            t[(first_i + 1):last_i] .= (UInt16(len) << 8) | vals[k]
            code += 1
        end
        code <<= 1
    end
    return t
end

@inline function _jpeg_symbol!(s::_JpegBits, t::Vector{UInt16})::Int64
    v = t[_jpeg_peek(s, 16) + 1]
    v == 0 && throw(ArgumentError("invalid Huffman code"))
    _jpeg_skip!(s, Int64(v >> 8))
    return Int64(v & 0xff)
end

# signed number of k bits
@inline function _jpeg_signed!(s::_JpegBits, k::Int64)::Int64
    k == 0 && return 0
    v = _jpeg_bits!(s, k)
    return v < (1 << (k - 1)) ? v - (1 << k) + 1 : v
end

# start of the data after the next restart marker
function _jpeg_restart!(s::_JpegBits)::Nothing
    o = s.o
    while o < length(s.b) && !(s.b[o] == 0xff && 0xd0 <= s.b[o + 1] <= 0xd7)
        o += 1
    end
    o < length(s.b) || throw(ArgumentError("image data are truncated"))
    s.o, s.buf, s.n, s.pad, s.ff = o + 2, 0, 0, 0, false
    return nothing
end

"""
    _jpeg_decode(b, nc, nr)

Image of `nc` columns × `nr` rows compressed with JPEG (sequential DCT with Huffman coding, 8 or 12 bits; lossless, 2 to 16 bits) or JPEG-LS.
"""
function _jpeg_decode(b::Vector{UInt8}, nc::Int64, nr::Int64)::Matrix{UInt32}
    length(b) > 4 && b[1:2] == [0xff, 0xd8] || throw(ArgumentError("not a JPEG image"))
    u16(o) = (Int64(b[o]) << 8) | b[o + 1]
    qt = [ones(Float64, 64) for _ = 1:4]
    dc = [UInt16[] for _ = 1:4]
    ac = [UInt16[] for _ = 1:4]
    ls_par = zeros(Int64, 5)
    sof = 0x00
    bits = 0
    tq = 1
    restart = 0
    o = 3
    while o + 3 <= length(b)
        b[o] == 0xff || throw(ArgumentError("invalid JPEG header"))
        m = b[o + 1]
        # filling bytes
        m == 0xff && (o += 1; continue)
        len = u16(o + 2)
        p = o + 4         # contents of the segment
        e = o + 1 + len   # its last byte
        len >= 2 && e <= length(b) || throw(ArgumentError("invalid JPEG header"))
        if m == 0xdb
            # quantization tables
            while p <= e
                wide = b[p] >> 4 != 0
                q = qt[(b[p] & 0x03) + 1]
                p + (wide ? 128 : 64) <= e || throw(ArgumentError("invalid JPEG header"))
                for i = 1:64
                    q[i] = wide ? u16(p + 2 * i - 1) : b[p + i]
                end
                p += wide ? 129 : 65
            end
        elseif m == 0xc4
            # Huffman tables
            while p <= e
                p + 16 <= e || throw(ArgumentError("invalid JPEG header"))
                n = sum(Int64, b[(p + 1):(p + 16)])
                p + 16 + n <= e || throw(ArgumentError("invalid JPEG header"))
                t = b[p] >> 4 == 0 ? dc : ac
                t[(b[p] & 0x03) + 1] =
                    _jpeg_huffman(b[(p + 1):(p + 16)], b[(p + 17):(p + 16 + n)])
                p += 17 + n
            end
        elseif m in (0xc0, 0xc1, 0xc3, 0xf7)
            # baseline, extended, lossless, JPEG-LS
            len >= 11 || throw(ArgumentError("invalid JPEG header"))
            sof = m
            bits = Int64(b[p])
            b[p + 5] == 1 || throw(ArgumentError("$(b[p + 5]) components, expected: 1"))
            (u16(p + 3), u16(p + 1)) == (nc, nr) || throw(
                ArgumentError(
                    "image of $(u16(p + 3)) × $(u16(p + 1)) pixels, expected: $nc × $nr",
                ),
            )
            2 <= bits <= 16 || throw(ArgumentError("invalid JPEG header"))
            tq = (b[p + 8] & 0x03) + 1
        elseif 0xc0 <= m <= 0xcf && m != 0xc8 && m != 0xcc
            throw(ArgumentError("this type of JPEG compression is not supported"))
        elseif m == 0xdd
            restart = u16(p)
        elseif m == 0xf8
            # JPEG-LS: MAXVAL, T1, T2, T3, RESET
            b[p] == 0x01 && len >= 13 ||
                throw(ArgumentError("this type of JPEG-LS compression is not supported"))
            ls_par .= [u16(p + 2 * k - 1) for k = 1:5]
        elseif m == 0xda
            # start of the image data; an image with one component has one scan
            sof == 0x00 && throw(ArgumentError("invalid JPEG header"))
            len >= 8 && b[p] == 1 || throw(ArgumentError("invalid JPEG header"))
            td = (b[p + 2] >> 4 & 0x03) + 1
            ta = (b[p + 2] & 0x03) + 1
            ss = Int64(b[p + 3])
            al = Int64(b[p + 5] & 0x0f)
            s = _JpegBits(b, e + 1; ls = sof == 0xf7)
            if sof == 0xf7
                restart == 0 ||
                    throw(ArgumentError("JPEG-LS with restart markers is not supported"))
                return _jpegls_scan(s, nc, nr, bits, ss, ls_par) .<< al
            end
            isempty(dc[td]) && throw(ArgumentError("no Huffman table"))
            sof == 0xc3 && return _jpeg_lossless(s, nc, nr, bits, ss, al, restart, dc[td])
            isempty(ac[ta]) && throw(ArgumentError("no Huffman table"))
            return _jpeg_dct(s, nc, nr, bits, restart, qt[tq], dc[td], ac[ta])
        end
        o = e + 1
    end
    return throw(ArgumentError("no image data"))
end

# ------------------------------------------------------------------------------
# JPEG: image data
# ------------------------------------------------------------------------------

# lossless: differences between the pixels and their predictions (`pred`: 1–7) from the pixels to the
# left (a), above (b) and above to the left (c)
function _jpeg_lossless(
    s::_JpegBits,
    nc::Int64,
    nr::Int64,
    bits::Int64,
    pred::Int64,
    al::Int64,
    restart::Int64,
    t::Vector{UInt16},
)::Matrix{UInt32}
    1 <= pred <= 7 || throw(ArgumentError("invalid JPEG predictor"))
    restart % nc == 0 || throw(ArgumentError("invalid JPEG restart interval"))
    x = zeros(Int64, nc, nr)
    first_row = 1
    for r = 1:nr
        if restart > 0 && r > 1 && (r - 1) % (restart ÷ nc) == 0
            _jpeg_restart!(s)
            first_row = r
        end
        for c = 1:nc
            p = if r == first_row
                c == 1 ? 1 << (bits - al - 1) : x[c - 1, r]
            elseif c == 1
                x[1, r - 1]
            else
                va, vb, vc = x[c - 1, r], x[c, r - 1], x[c - 1, r - 1]
                pred == 1 ? va :
                pred == 2 ? vb :
                pred == 3 ? vc :
                pred == 4 ? va + vb - vc :
                pred == 5 ? va + ((vb - vc) >> 1) :
                pred == 6 ? vb + ((va - vc) >> 1) : (va + vb) >> 1
            end
            k = _jpeg_symbol!(s, t)
            k <= 16 || throw(ArgumentError("invalid Huffman code"))
            x[c, r] = (p + (k == 16 ? 32768 : _jpeg_signed!(s, k))) & 0xffff
        end
    end
    return UInt32.(x) .<< al
end

# sequential DCT: blocks of 8 × 8 pixels
function _jpeg_dct(
    s::_JpegBits,
    nc::Int64,
    nr::Int64,
    bits::Int64,
    restart::Int64,
    q::Vector{Float64},
    dc::Vector{UInt16},
    ac::Vector{UInt16},
)::Matrix{UInt32}
    # inverse DCT of a block: m * coefficients * m'
    m = [(v == 0 ? sqrt(1 / 8) : 0.5) * cospi((2 * i + 1) * v / 16) for i = 0:7, v = 0:7]
    x = zeros(UInt32, nc, nr)
    blk = zeros(Float64, 8, 8)
    tmp = similar(blk)
    top = (1 << bits) - 1
    prev = 0
    n = 0
    for r0 = 0:8:(nr - 1), c0 = 0:8:(nc - 1)
        if restart > 0 && n > 0 && n % restart == 0
            _jpeg_restart!(s)
            prev = 0
        end
        n += 1
        fill!(blk, 0)
        k = _jpeg_symbol!(s, dc)
        k <= 16 || throw(ArgumentError("invalid Huffman code"))
        prev += _jpeg_signed!(s, k)
        blk[1] = prev * q[1]
        i = 2
        while i <= 64
            v = _jpeg_symbol!(s, ac)
            z, k = v >> 4, v & 0x0f
            if k == 0
                # 16 zeros or the end of the block
                z == 15 || break
                i += 16
                continue
            end
            i += z
            i <= 64 || throw(ArgumentError("invalid JPEG block"))
            blk[_JPEG_ZIGZAG[i]] = _jpeg_signed!(s, k) * q[i]
            i += 1
        end
        LinearAlgebra.mul!(tmp, m, blk)
        LinearAlgebra.mul!(blk, tmp, m')
        for r = 1:min(8, nr - r0), c = 1:min(8, nc - c0)
            x[c0 + c, r0 + r] = clamp(round(Int64, blk[c, r]) + (top + 1) ÷ 2, 0, top)
        end
    end
    return x
end

# ------------------------------------------------------------------------------
# JPEG-LS: image data (ITU-T T.87)
# ------------------------------------------------------------------------------

# lengths of the runs: 2^J
const _JPEGLS_J = [
    0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3,
    4, 4, 5, 5, 6, 6, 7, 7, 8, 9, 10, 11, 12, 13, 14, 15,
]

# threshold: `low` if the value is out of the range
_jpegls_limit(v::Int64, low::Int64, maxval::Int64)::Int64 = low <= v <= maxval ? v : low

# gradient: 9 levels, `t`: thresholds
@inline _jpegls_level(d::Int64, near::Int64, t::NTuple{3, Int64})::Int64 =
    d <= -t[3] ? -4 :
    d <= -t[2] ? -3 :
    d <= -t[1] ? -2 :
    d < -near ? -1 : d <= near ? 0 : d < t[1] ? 1 : d < t[2] ? 2 : d < t[3] ? 3 : 4

# value of the pixel: prediction p, error err
@inline function _jpegls_value(
    p::Int64,
    err::Int64,
    near::Int64,
    maxval::Int64,
    range::Int64,
)::Int64
    st = 2 * near + 1
    v = p + err * st
    v = v < -near ? v + range * st : v > maxval + near ? v - range * st : v
    return clamp(v, 0, maxval)
end

# Golomb code with the parameter k
@inline function _jpegls_golomb!(s::_JpegBits, k::Int64, limit::Int64, qbpp::Int64)::Int64
    z = 0
    while _jpeg_bits!(s, 1) == 0
        z += 1
        z <= limit || throw(ArgumentError("invalid JPEG-LS code"))
    end
    z < limit - qbpp - 1 && return (z << k) | _jpeg_bits!(s, k)
    return _jpeg_bits!(s, qbpp) + 1
end

function _jpegls_scan(
    s::_JpegBits,
    nc::Int64,
    nr::Int64,
    bits::Int64,
    near::Int64,
    par::Vector{Int64},
)::Matrix{UInt32}
    # parameters; 0: default
    maxval = par[1] == 0 ? (1 << bits) - 1 : par[1]
    if maxval >= 128
        f = (min(maxval, 4095) + 128) ÷ 256
        t1 = _jpegls_limit(f + 2 + 3 * near, near + 1, maxval)
        t2 = _jpegls_limit(4 * f + 3 + 5 * near, t1, maxval)
        t3 = _jpegls_limit(17 * f + 4 + 7 * near, t2, maxval)
    else
        f = 256 ÷ (maxval + 1)
        t1 = _jpegls_limit(max(2, 3 ÷ f + 3 * near), near + 1, maxval)
        t2 = _jpegls_limit(max(3, 7 ÷ f + 5 * near), t1, maxval)
        t3 = _jpegls_limit(max(4, 21 ÷ f + 7 * near), t2, maxval)
    end
    par[2] == 0 || (t1 = par[2])
    par[3] == 0 || (t2 = par[3])
    par[4] == 0 || (t3 = par[4])
    th = (t1, t2, t3)
    reset = par[5] == 0 ? 64 : par[5]
    st = 2 * near + 1
    range = (maxval + 2 * near) ÷ st + 1
    clog2(v) = 64 - leading_zeros(v - 1)
    qbpp = clog2(range)
    bpp = max(2, clog2(maxval + 1))
    limit = 2 * (bpp + max(8, bpp))

    # contexts: 1–364 regular, 365 and 366 end of a run (nn: number of negative errors)
    va = fill(max(2, (range + 32) ÷ 64), 366)
    vb = zeros(Int64, 366)
    vc = zeros(Int64, 366)
    vn = ones(Int64, 366)
    nn = zeros(Int64, 366)
    run_i = 1

    x = zeros(UInt32, nc, nr)
    # previous and current row, with one pixel added at both ends
    prev = zeros(Int64, nc + 2)
    cur = zeros(Int64, nc + 2)
    for r = 1:nr
        prev[nc + 2] = prev[nc + 1]
        cur[1] = prev[2]
        i = 2
        while i <= nc + 1
            ra, rb, rc, rd = cur[i - 1], prev[i], prev[i - 1], prev[i + 1]
            d1, d2, d3 = rd - rb, rb - rc, rc - ra
            if abs(d1) > near || abs(d2) > near || abs(d3) > near
                # regular mode
                q =
                    81 * _jpegls_level(d1, near, th) + 9 * _jpegls_level(d2, near, th) +
                    _jpegls_level(d3, near, th)
                sg = q < 0 ? -1 : 1
                q = abs(q)
                p =
                    rc >= max(ra, rb) ? min(ra, rb) :
                    rc <= min(ra, rb) ? max(ra, rb) : ra + rb - rc
                p = clamp(p + sg * vc[q], 0, maxval)
                k = 0
                while vn[q] << k < va[q]
                    k += 1
                end
                e = _jpegls_golomb!(s, k, limit, qbpp)
                err = iseven(e) ? e ÷ 2 : -(e + 1) ÷ 2
                near == 0 && k == 0 && 2 * vb[q] <= -vn[q] && (err = -err - 1)
                vb[q] += err * st
                va[q] += abs(err)
                if vn[q] == reset
                    va[q] >>= 1
                    vb[q] >>= 1
                    vn[q] >>= 1
                end
                vn[q] += 1
                if vb[q] <= -vn[q]
                    vb[q] = max(vb[q] + vn[q], -vn[q] + 1)
                    vc[q] = max(vc[q] - 1, -128)
                elseif vb[q] > 0
                    vb[q] = min(vb[q] - vn[q], 0)
                    vc[q] = min(vc[q] + 1, 127)
                end
                cur[i] = _jpegls_value(p, sg * err, near, maxval, range)
                i += 1
                continue
            end
            # run of the same values
            while i <= nc + 1 && _jpeg_bits!(s, 1) == 1
                n = 1 << _JPEGLS_J[run_i]
                n <= nc + 2 - i && (run_i = min(run_i + 1, 32))
                n = min(n, nc + 2 - i)
                cur[i:(i + n - 1)] .= ra
                i += n
                i > nc + 1 && @goto row_end
            end
            n = _jpeg_bits!(s, _JPEGLS_J[run_i])
            i + n <= nc + 1 || throw(ArgumentError("invalid JPEG-LS run"))
            cur[i:(i + n - 1)] .= ra
            i += n
            # the pixel that ends the run
            rb = prev[i]
            same = abs(ra - rb) <= near
            q = same ? 366 : 365
            tmp = same ? va[q] + (vn[q] >> 1) : va[q]
            k = 0
            while vn[q] << k < tmp
                k += 1
            end
            e = _jpegls_golomb!(s, k, limit - _JPEGLS_J[run_i] - 1, qbpp)
            v = e + same
            err = (v + 1) ÷ 2
            (k != 0 || 2 * nn[q] >= vn[q]) == isodd(v) && (err = -err)
            err < 0 && (nn[q] += 1)
            va[q] += (e + 1 - same) >> 1
            if vn[q] == reset
                va[q] >>= 1
                vn[q] >>= 1
                nn[q] >>= 1
            end
            vn[q] += 1
            err = !same && ra > rb ? -err : err
            cur[i] = _jpegls_value(same ? ra : rb, err, near, maxval, range)
            run_i = max(run_i - 1, 1)
            i += 1
        end
        @label row_end
        for c = 1:nc
            x[c, r] = cur[c + 1]
        end
        prev, cur = cur, prev
    end
    return x
end

# ------------------------------------------------------------------------------
# JPEG 2000 (OpenJPEG)
# ------------------------------------------------------------------------------

# compressed data read by OpenJPEG
mutable struct _J2kSource
    b::Vector{UInt8}
    o::Int64   # number of bytes already read
end

function _j2k_read(buf::Ptr{Cvoid}, n::Csize_t, src::Ptr{Cvoid})::Csize_t
    s = unsafe_pointer_to_objref(src)::_J2kSource
    k = min(Int64(n), length(s.b) - s.o)
    k <= 0 && return typemax(Csize_t)
    GC.@preserve s unsafe_copyto!(Ptr{UInt8}(buf), pointer(s.b, s.o + 1), k)
    s.o += k
    return k
end

function _j2k_skip(n::Int64, src::Ptr{Cvoid})::Int64
    s = unsafe_pointer_to_objref(src)::_J2kSource
    k = clamp(s.o + n, 0, length(s.b)) - s.o
    k == 0 && n != 0 && return -1
    s.o += k
    return k
end

function _j2k_seek(o::Int64, src::Ptr{Cvoid})::Cint
    s = unsafe_pointer_to_objref(src)::_J2kSource
    0 <= o <= length(s.b) || return 0
    s.o = o
    return 1
end

# structures of OpenJPEG (openjpeg.h): image and its component
struct _J2kImage
    x0::UInt32
    y0::UInt32
    x1::UInt32
    y1::UInt32
    numcomps::UInt32
    color_space::Cint
    comps::Ptr{Cvoid}
    icc_profile_buf::Ptr{UInt8}
    icc_profile_len::UInt32
end

struct _J2kComponent
    dx::UInt32
    dy::UInt32
    w::UInt32
    h::UInt32
    x0::UInt32
    y0::UInt32
    prec::UInt32
    bpp::UInt32
    sgnd::UInt32
    resno_decoded::UInt32
    factor::UInt32
    data::Ptr{Int32}
    alpha::UInt16
end

"""
    _j2k_decode(b, nc, nr)

Image of `nc` columns × `nr` rows compressed with JPEG 2000 (codestream or JP2 file).
"""
function _j2k_decode(b::Vector{UInt8}, nc::Int64, nr::Int64)::Matrix{UInt32}
    length(b) > 12 || throw(ArgumentError("not a JPEG 2000 image"))
    # codec: 0 codestream, 2 JP2 file
    codec_type = b[1:4] == [0xff, 0x4f, 0xff, 0x51] ? 0 : 2
    src = _J2kSource(b, 0)
    # larger than the structure of the parameters (about 8.3 kB)
    par = zeros(UInt8, 16384)
    image = Ref{Ptr{_J2kImage}}(C_NULL)
    codec = @ccall libopenjp2.opj_create_decompress(codec_type::Cint)::Ptr{Cvoid}
    stream = @ccall libopenjp2.opj_stream_create(65536::Csize_t, 1::Cint)::Ptr{Cvoid}
    try
        (codec == C_NULL || stream == C_NULL) && throw(ArgumentError("OpenJPEG failed"))
        f_read = @cfunction(_j2k_read, Csize_t, (Ptr{Cvoid}, Csize_t, Ptr{Cvoid}))
        f_skip = @cfunction(_j2k_skip, Int64, (Int64, Ptr{Cvoid}))
        f_seek = @cfunction(_j2k_seek, Cint, (Int64, Ptr{Cvoid}))
        GC.@preserve src begin
            p_src = pointer_from_objref(src)
            @ccall libopenjp2.opj_stream_set_read_function(
                stream::Ptr{Cvoid},
                f_read::Ptr{Cvoid},
            )::Cvoid
            @ccall libopenjp2.opj_stream_set_skip_function(
                stream::Ptr{Cvoid},
                f_skip::Ptr{Cvoid},
            )::Cvoid
            @ccall libopenjp2.opj_stream_set_seek_function(
                stream::Ptr{Cvoid},
                f_seek::Ptr{Cvoid},
            )::Cvoid
            @ccall libopenjp2.opj_stream_set_user_data(
                stream::Ptr{Cvoid},
                p_src::Ptr{Cvoid},
                C_NULL::Ptr{Cvoid},
            )::Cvoid
            @ccall libopenjp2.opj_stream_set_user_data_length(
                stream::Ptr{Cvoid},
                length(b)::UInt64,
            )::Cvoid
            @ccall libopenjp2.opj_set_default_decoder_parameters(par::Ptr{UInt8})::Cvoid
            ok =
                (@ccall libopenjp2.opj_setup_decoder(
                    codec::Ptr{Cvoid},
                    par::Ptr{UInt8},
                )::Cint) !=
                0 &&
                (@ccall libopenjp2.opj_read_header(
                    stream::Ptr{Cvoid},
                    codec::Ptr{Cvoid},
                    image::Ptr{Ptr{_J2kImage}},
                )::Cint) != 0
            ok || throw(ArgumentError("invalid JPEG 2000 header"))
            # size of the image checked before it is decoded
            im = unsafe_load(image[])
            im.numcomps == 1 ||
                throw(ArgumentError("$(im.numcomps) components, expected: 1"))
            (Int64(im.x1) - im.x0, Int64(im.y1) - im.y0) == (nc, nr) || throw(
                ArgumentError(
                    "image of $(Int64(im.x1) - im.x0) × $(Int64(im.y1) - im.y0) pixels, " *
                    "expected: $nc × $nr",
                ),
            )
            ok =
                (@ccall libopenjp2.opj_decode(
                    codec::Ptr{Cvoid},
                    stream::Ptr{Cvoid},
                    image[]::Ptr{_J2kImage},
                )::Cint) != 0
            ok || throw(ArgumentError("JPEG 2000 data are damaged"))
        end
        c = unsafe_load(Ptr{_J2kComponent}(unsafe_load(image[]).comps))
        c.data != C_NULL && (c.w, c.h) == (nc, nr) ||
            throw(ArgumentError("JPEG 2000 data are damaged"))
        return reinterpret.(UInt32, unsafe_wrap(Array, c.data, (nc, nr)))
    finally
        image[] == C_NULL ||
            @ccall libopenjp2.opj_image_destroy(image[]::Ptr{_J2kImage})::Cvoid
        stream == C_NULL || @ccall libopenjp2.opj_stream_destroy(stream::Ptr{Cvoid})::Cvoid
        codec == C_NULL || @ccall libopenjp2.opj_destroy_codec(codec::Ptr{Cvoid})::Cvoid
    end
end

# ------------------------------------------------------------------------------
# frames
# ------------------------------------------------------------------------------

"""
    _dcm_fragments(px, nf)

Compressed data of each of the `nf` frames; `px`: items of the pixel data: table of the offsets of the frames (may be empty) and the fragments of the data.
"""
function _dcm_fragments(px::AbstractVector, nf::Int64)::Vector{Vector{UInt8}}
    items = [Vector{UInt8}(vec(collect(v))) for v in px]
    length(items) >= 2 || throw(ArgumentError("no image data"))
    fr = items[2:end]
    nf == 1 && return [reduce(vcat, fr)]
    length(fr) == nf && return fr
    # frames of several fragments: the offsets are counted from the first fragment, with the
    # headers of the items (8 bytes)
    length(items[1]) == 4 * nf || throw(
        ArgumentError("$(length(fr)) fragments cannot be assigned to $nf frames"),
    )
    start = Int64.(ltoh.(reinterpret(UInt32, items[1])))
    pos = cumsum([0; [length(v) + 8 for v in fr[1:(end - 1)]]])
    return map(1:nf) do k
        i = findall(p -> p >= start[k] && (k == nf || p < start[k + 1]), pos)
        isempty(i) && throw(ArgumentError("no data of frame $k"))
        return reduce(vcat, fr[i])
    end
end

"""
    _dcm_decompress(px, codec, nc, nr, nf; <keyword arguments>)

Decompress `nf` images of `nc` columns × `nr` rows.

# Arguments

- `px::AbstractVector`: items of the pixel data (see `_dcm_fragments()`)
- `codec::Symbol`: `:rle`, `:jpeg`, `:jpegls` or `:jpeg2000`
- `allocated::Int64`: number of bits allocated for a pixel (8, 16 or 32)
- `stored::Int64`: number of bits of a pixel
- `signed::Bool`: are the pixels signed numbers

# Returns

- `Array{<:Integer, 3}`: columns × rows × frames
"""
function _dcm_decompress(
    px::AbstractVector,
    codec::Symbol,
    nc::Int64,
    nr::Int64,
    nf::Int64;
    allocated::Int64,
    stored::Int64,
    signed::Bool,
)::Array{<:Integer, 3}
    allocated in (8, 16, 32) && 1 <= stored <= allocated ||
        throw(ArgumentError("invalid number of bits"))
    t = Dict(8 => (UInt8, Int8), 16 => (UInt16, Int16), 32 => (UInt32, Int32))
    x = Array{t[allocated][signed + 1], 3}(undef, nc, nr, nf)
    # RLE: all allocated bits, as in the uncompressed images
    n = codec === :rle ? allocated : stored
    mask = (Int64(1) << n) - 1
    for (k, b) in enumerate(_dcm_fragments(px, nf))
        y =
            codec === :rle ? _rle_decode(b, nc, nr, allocated ÷ 8) :
            codec === :jpeg2000 ? _j2k_decode(b, nc, nr) : _jpeg_decode(b, nc, nr)
        # (an array of a type known only at run time: broadcast)
        x[:, :, k] .= ifelse.(
            signed .&& (y .>> (n - 1)) .& 1 .== 1,
            Int64.(y .& mask) .- mask .- 1,
            Int64.(y .& mask),
        )
    end
    return x
end
