export import_artinis

# files of Artinis OxySoft (little-endian):
# - "OXY3", "OXY4" or "OXY5", 4 zero bytes, size of the header (Int64)
# - header: XML, UTF-16; OXY5: compressed (zlib)
# - blocks: size (Int64), type (Int32; ≥ 2: samples, -1: index of the samples), OXY4 and OXY5: 8 other
#   bytes, contents (OXY4 and OXY5: compressed, zlib)
# - sample: number (Int32), optical densities of all receiver-transmitter pairs (transmitters change
#   first), auxiliary channels (AD converter)
#   - OXY3, OXY4: optical density: UInt16, 1/4000
#   - OXY5: Float32
# The optical density is log10(full scale / intensity): 10^-OD is the intensity as a fraction of the
# full scale. Layout and scale were found by comparison of recordings available in several formats
# (.oxy3, .oxy4, .oxy5, SNIRF).

"""
    import_artinis(file_name; <keyword arguments>)

Load an Artinis OxySoft recording (`.oxy3`, `.oxy4`, `.oxy5`; e.g. Brite, OctaMon, PortaLite, OxyMon) and return a `NeuroAnalyzer.NEURO` object.

- signal: light intensity (channels of type `nirs_int`) as a fraction of the full scale of the detector; OxySoft stores optical densities (`log10(1 / intensity)`), which are converted to intensities, so that the recording is processed in the same way as recordings of other systems (`intensity2od()`, `od2conc()`)
- source-detector pairs: pairs of the optode template; if the template is not known, all pairs with a signal (pairs that were not used contain no light in most samples)
- wavelengths: the wavelengths of the lasers differ slightly between the sources (e.g. 751–765 nm); the median wavelength is used for all sources, the wavelengths of the sources are added to the header notes
- auxiliary channels (AD converter, motion sensors, battery): channels of type `nirs_aux`, in the units of the file; not imported if they are constant
- events: markers of type `stim`, the value is the description (if empty: the name) of the event; events marked as ignored and repeated events are not imported
- lost samples: the signal is not filled; the joins are marked with markers of type `boundary` (value: duration of the gap)
- optode locations: positions of the optodes in the template (2D, mm). The template describes only the distances within groups of optodes (e.g. of one hemisphere): the groups are placed next to each other, their distance is arbitrary

The optode template is stored only in some `.oxy5` files; other files contain only its number. The templates are in the file `optodetemplates.xml` of the OxySoft program, use `template` to read it. Without the template the positions of the optodes are not known, and older recordings (OxyMon) may contain pairs of distant optodes.

# Arguments

- `file_name::String`: name of the file to load
- `template::String=""`: name of the file with the optode templates (`optodetemplates.xml` of OxySoft); not used if the recording contains its template

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`, `import_snirf()`, `import_nirx()`, `intensity2od()`

# Examples

```julia
nirs = import_artinis("recording.oxy5")
nirs = import_artinis("recording.oxy4"; template = "optodetemplates.xml")
```
"""
function import_artinis(file_name::String; template::String = "")::NA.NEURO
    # validate
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    isempty(template) || isfile(template) ||
        throw(ArgumentError("File $template cannot be loaded."))
    b = read(file_name)
    _is_artinis(b) || throw(ArgumentError("$file_name is not an Artinis OxySoft file."))

    root, pos = _artinis_header(b, file_name)
    raw = _artinis_blocks(b, pos, file_name)
    lay = _artinis_layout(root, raw, Int64(b[4] - UInt8('0')), file_name)
    n = lay.n
    fs = _artinis_rate(root)
    isnothing(fs) && throw(ArgumentError("$file_name: unknown sampling rate."))

    # number of each sample (0-based): lost samples are missing
    counter = Int64.(_artinis_column(raw, lay, 0, Int32))

    # optodes and their pairs
    tpl = _artinis_template(root, template)
    if isnothing(tpl)
        id = join(unique(_artinis_template_ids(root)), ", ")
        _warn(
            "Optode template (ID: $id) is not in the file: all source-detector pairs with a signal are imported, positions of the optodes are not known. " *
            (
                isempty(template) ?
                "Use the template argument to read the templates of OxySoft." :
                "The template was not found in $template."
            ),
        )
    end
    od(p) =
        lay.float ? Float64.(_artinis_column(raw, lay, 4 + 4 * (p - 1), Float32)) :
        _artinis_column(raw, lay, 4 + 2 * (p - 1), UInt16) ./ 4000
    probe = if isnothing(tpl)
        # (pairs that were not used: no light, except for single samples)
        active = [_artinis_active(od(p)) for p = 1:(lay.pairs)]
        _artinis_probe(lay, active)
    else
        _artinis_probe(lay, tpl)
    end
    isempty(probe.pairs) && throw(ArgumentError("$file_name contains no signals."))

    # one channel per pair and wavelength, sorted by wavelength
    wl = _artinis_wavelengths(lay, probe.src)
    ch = NamedTuple{(:pair, :src, :det, :wl), NTuple{4, Int64}}[]
    for w in eachindex(wl), (s, d) in probe.pairs
        src = probe.src[s]
        for l in lay.sources[src.stack][src.k]
            argmin(abs.(wl .- lay.lasers[src.stack][l])) == w || continue
            push!(
                ch,
                (
                    pair = _artinis_pair(lay, src.stack, probe.det[d].rx, l),
                    src = s, det = d, wl = w,
                ),
            )
        end
    end
    data = zeros(length(ch), n)
    for (idx, c) in enumerate(ch)
        data[idx, :] = exp10.(-od(c.pair))
    end
    src_labels = [o.label for o in probe.src]
    det_labels = [o.label for o in probe.det]
    clabels = [
        "$(src_labels[c.src])_$(det_labels[c.det]) $(round(Int64, wl[c.wl]))" for c in ch
    ]
    ch_type = fill("nirs_int", length(ch))
    units = fill("a.u.", length(ch))
    # (length of these: optical channels only)
    opt_pairs = Int64[getfield(c, f) for c in ch, f in (:src, :det)]
    wl_index = [c.wl for c in ch]

    # auxiliary channels
    aux_names = _artinis_aux_names(root, lay.adc)
    for k = 1:(lay.adc)
        o = 4 + lay.pairs * (lay.float ? 4 : 2) + (k - 1) * lay.adc_size
        x = Float64.(_artinis_column(raw, lay, o, lay.adc_size == 4 ? Float32 : Int16))
        allequal(x) && continue
        data = vcat(data, permutedims(x))
        push!(clabels, aux_names[k])
        push!(ch_type, "nirs_aux")
        push!(units, "")
    end
    ch_n = length(clabels)

    # events (numbers of the samples) and lost samples
    markers = _artinis_events(root, counter, fs)
    gap = diff(counter) .- 1
    lost = findall(>(0), gap)
    if !isempty(lost)
        _info(
            "$(length(lost)) gap$(_pl(length(lost))) of the signal (lost samples; " *
            "$(round(sum(gap[lost]) / fs; digits = 3)) s), marked with boundary markers",
        )
        append!(
            markers,
            _boundary_markers(
                lost ./ fs,
                ["gap: $(round(gap[k] / fs; digits = 3)) s" for k in lost],
            ),
        )
        sort!(markers, :start)
    end

    data, sampling_rate = _integer_rate(reshape(data, ch_n, n, 1), fs)

    opt = vcat(probe.src, probe.det)
    zero_col() = zeros(length(opt))
    locs = DataFrame(
        :label => [o.label for o in opt],
        :loc_radius => zero_col(), :loc_theta => zero_col(),
        :loc_x => [o.x for o in opt], :loc_y => [o.y for o in opt],
        :loc_z => zero_col(),
        :loc_radius_sph => zero_col(), :loc_theta_sph => zero_col(),
        :loc_phi_sph => zero_col(),
    )
    _locs_convert!(locs; from = :cart, to = [:sph, :pol])

    s = _create_subject(;
        id = "", first_name = "", middle_name = "", last_name = "",
        head_circumference = -1, nasion_inion = -1, tragus_tragus = -1,
        handedness = "", weight = -1, height = -1,
    )
    start = _artinis_datetime(root)
    r = _create_recording_nirs(;
        data_type = "nirs",
        file_name = file_name,
        file_type = "Artinis",
        recording = "",
        recording_date = start[1],
        recording_time = start[2],
        wavelengths = wl,
        wavelength_index = wl_index,
        optode_pairs = opt_pairs,
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        clabels = clabels,
        units = units,
        src_labels = src_labels,
        det_labels = det_labels,
        opt_labels = vcat(src_labels, det_labels),
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, ch_n),
        length_unit = isnothing(tpl) ? "" : "mm",
    )
    software = strip(
        _xml_text(root, "Application") * " " *
        replace(_xml_text(root, "Version"), r"^version\s*"i => ""),
    )
    lasers = [
        o.label * " " *
        join(
            sort([round(Int64, lay.lasers[o.stack][l]) for l in lay.sources[o.stack][o.k]]),
            "/",
        )
        for o in probe.src
    ]
    dpf = unique(
        x for x in strip.(EzXML.nodecontent.(_xml_find(root, "DPF"))) if !(x in ("", "0"))
    )
    obj = NA.NEURO(
        _create_header(;
            subject = s,
            recording = r,
            notes = _header_notes(
                "Software" => software,
                "Device" => join(
                    [
                        something(_xml_attr(d, "ID"), "") for
                        d in _xml_children(root, "Device")
                    ],
                    ", ",
                ),
                "Optode template" =>
                    isnothing(tpl) ? join(unique(_artinis_template_ids(root)), ", ") :
                    tpl.name,
                "DPF" => join(dpf, ", "),
                "Wavelengths (nm)" => join(lasers, ", "),
                "Description" => _xml_text(root, "Description"),
            ),
        ),
        String[],
        markers,
        locs,
        _time_axis(size(data, 2), sampling_rate),
        _time_axis(size(data, 2), sampling_rate),
        data,
    )
    _set_locs_coord!(obj, "", isnothing(tpl) ? "" : "mm")
    _imported(obj)
    return obj
end

# is it a file of OxySoft?
_is_artinis(b::AbstractVector{UInt8})::Bool =
    length(b) >= 28 && view(b, 1:3) == codeunits("OXY") &&
    b[4] in UInt8('3'):UInt8('5') && all(iszero, view(b, 5:8))

# little-endian number at `pos` (0-based)
_artinis_int(b::Vector{UInt8}, pos::Int64, ::Type{T}) where {T} =
    Int64(ltoh(only(reinterpret(T, b[(pos + 1):(pos + sizeof(T))]))))

"""
    _artinis_header(b, file_name)

Header of an OxySoft file.

# Returns

- `Tuple{EzXML.Node, Int64}`: root element of the header, position of the first block (0-based)
"""
function _artinis_header(b::Vector{UInt8}, file_name::String)::Tuple{EzXML.Node, Int64}
    first_byte = b[4] == UInt8('3') ? 20 : 28
    n = _artinis_int(b, 8, Int64)
    0 < n <= length(b) - first_byte ||
        throw(ArgumentError("$file_name: the header is damaged."))
    x = b[(first_byte + 1):(first_byte + n)]
    txt = try
        b[4] == UInt8('5') && (x = transcode(CodecZlib.ZlibDecompressor, x))
        # UTF-16, zero-terminated
        t = ltoh.(reinterpret(UInt16, x[1:(2 * (length(x) ÷ 2))]))
        k = something(findfirst(iszero, t), length(t) + 1)
        chopprefix(transcode(String, t[1:(k - 1)]), "\ufeff")
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$file_name: the header is damaged."))
    end
    doc = try
        EzXML.parsexml(txt)
    catch err
        err isa EzXML.XMLError || rethrow()
        throw(ArgumentError("$file_name: the header is not a valid XML text."))
    end
    return EzXML.root(doc), first_byte + n
end

# contents of the blocks with the samples; `pos`: position of the first block (0-based)
function _artinis_blocks(b::Vector{UInt8}, pos::Int64, file_name::String)::Vector{UInt8}
    v3 = b[4] == UInt8('3')
    head = v3 ? 12 : 20
    raw = UInt8[]
    while pos + head <= length(b)
        n = _artinis_int(b, pos, Int64)
        type = _artinis_int(b, pos + 8, Int32)
        # (after the last block of samples: the index or zeros)
        (n <= 0 || type < 0) && break
        pos += head
        x = b[(pos + 1):min(pos + n, length(b))]
        ok = length(x) == n
        if !v3
            x = try
                transcode(CodecZlib.ZlibDecompressor, x)
            catch err
                err isa InterruptException && rethrow()
                ok = false
                UInt8[]
            end
        end
        append!(raw, x)
        if !ok
            isempty(raw) && throw(ArgumentError("$file_name is damaged."))
            _warn("$file_name is not complete: the end of the recording is missing.")
            break
        end
        pos += n
    end
    isempty(raw) && throw(ArgumentError("$file_name contains no signals."))
    return raw
end

"""
    _artinis_layout(root, raw, version, file_name)

Layout of the samples in an OxySoft file.

A file of several devices ("stacks") contains either the pairs of the receivers and transmitters of each device, or (devices joined into one) all pairs. The number of samples in the header is not used to find the size of a sample, as it may be different in damaged files; the sizes are checked with the numbers of the first samples.

# Returns

- `NamedTuple`:
    - `lasers::Vector{Vector{Float64}}`: wavelengths of the lasers of each stack
    - `sources::Vector{Vector{Vector{Int64}}}`: lasers of each source of each stack
    - `rx::Vector{Int64}`: number of receivers of each stack
    - `pairs::Int64`: number of receiver-laser pairs
    - `adc::Int64`, `adc_size::Int64`: number of auxiliary channels, bytes per value
    - `float::Bool`: optical densities are Float32
    - `width::Int64`: bytes per sample
    - `n::Int64`: number of samples
"""
function _artinis_layout(
    root::EzXML.Node,
    raw::Vector{UInt8},
    version::Int64,
    file_name::String,
)::@NamedTuple{
    lasers::Vector{Vector{Float64}},
    sources::Vector{Vector{Vector{Int64}}},
    rx::Vector{Int64},
    pairs::Int64,
    adc::Int64,
    adc_size::Int64,
    float::Bool,
    width::Int64,
    n::Int64,
}
    int(name) = something(tryparse(Int64, _xml_text(root, name)), 0)
    stack(e) = something(_xml_attr(e, "Stack"), "0")
    laser_e = _xml_children(root, "Laser")
    all_wl =
        [something(tryparse(Float64, _xml_text(e, "Wavelength")), 0.0) for e in laser_e]
    rx_n, adc = int("nRx"), int("nADC")
    (isempty(all_wl) || any(<=(0), all_wl) || rx_n < 1) && throw(
        ArgumentError("$file_name: lasers or receivers are not described in the header."),
    )

    # devices
    ids = unique(stack.(laser_e))
    rx = [count(==(i) ∘ stack, _xml_children(root, "APD")) for i in ids]
    lasers = [all_wl[stack.(laser_e) .== i] for i in ids]
    options = Tuple{Vector{Vector{Float64}}, Vector{Int64}}[([all_wl], [rx_n])]
    length(ids) > 1 && sum(rx) == rx_n && pushfirst!(options, (lasers, rx))

    float = version == 5
    od_size = float ? 4 : 2
    for (l, r) in options, adc_size in (float ? (4,) : version == 4 ? (4, 2) : (2, 4))
        pairs = sum(length.(l) .* r)
        width = 4 + pairs * od_size + adc * adc_size
        n = length(raw) ÷ width
        n_hdr = int("nbSamples")
        n_hdr > 0 && (n = min(n, n_hdr))
        n > 0 || continue
        # (a few samples may be lost)
        c = [_artinis_int(raw, k * width, Int32) for k = 0:(min(n, 20) - 1)]
        c[1] >= 0 && all(x -> 0 < x < 1000, diff(c)) || continue
        n < n_hdr && _info("$n of $n_hdr samples are in the file")
        return (
            lasers = l, sources = _artinis_sources.(l), rx = r, pairs = pairs, adc = adc,
            adc_size = adc_size, float = float, width = width, n = n,
        )
    end
    return throw(ArgumentError("$file_name: the layout of the samples is not known."))
end

# lasers of each source: consecutive lasers; a wavelength similar to one of the previous ones begins
# the next source, e.g. 762, 842, 764, 844
function _artinis_sources(wl::Vector{Float64})::Vector{Vector{Int64}}
    out = Vector{Int64}[]
    for k in eachindex(wl)
        if isempty(out) || any(j -> abs(wl[j] - wl[k]) < 20, out[end])
            push!(out, [k])
        else
            push!(out[end], k)
        end
    end
    return out
end

# values at `offset` (bytes) of all samples
function _artinis_column(
    raw::Vector{UInt8},
    lay::NamedTuple,
    offset::Int64,
    ::Type{T},
)::Vector{T} where {T}
    x = reshape(view(raw, 1:(lay.width * lay.n)), lay.width, lay.n)
    return ltoh.(reinterpret(T, vec(x[(offset + 1):(offset + sizeof(T)), :])))
end

# position of a receiver-laser pair in a sample
_artinis_pair(lay::NamedTuple, stack::Int64, rx::Int64, laser::Int64)::Int64 =
    sum(length(lay.lasers[k]) * lay.rx[k] for k = 1:(stack - 1); init = 0) +
    (rx - 1) * length(lay.lasers[stack]) + laser

# does the detector receive light? (optical density of an intensity of 1/2^16 of the full scale: no
# light)
_artinis_active(od::Vector{Float64})::Bool =
    !allequal(od) && abs(median(od) - log10(2^16)) > 0.001

# sampling rate in Hz (`nothing`: not known)
function _artinis_rate(root::EzXML.Node)::Union{Nothing, Float64}
    fs = tryparse(Float64, _xml_text(root, "SampleRate"))
    !isnothing(fs) && fs > 0 && return fs
    ts = tryparse(Float64, _xml_text(root, "SampleTime"))
    return isnothing(ts) || ts <= 0 ? nothing : 1 / ts
end

# date ("yyyy-mm-dd") and time ("HH:MM:SS") of the recording, e.g. "2021-08-02 14:37:21.645",
# "2011/02/11 15:16:25"
function _artinis_datetime(root::EzXML.Node)::Tuple{String, String}
    for name in ("Date", "CreateDate")
        m = match(
            r"^(\d{4})[-/](\d{1,2})[-/](\d{1,2})\s+(\d{1,2}:\d{2}:\d{2})",
            _xml_text(root, name),
        )
        isnothing(m) && continue
        return (
            join((m[1], lpad(m[2], 2, '0'), lpad(m[3], 2, '0')), "-"),
            lpad(m[4], 8, '0'),
        )
    end
    return ("", "")
end

# names of the auxiliary channels (unique), e.g. "Battery_id_16101"
function _artinis_aux_names(root::EzXML.Node, n::Int64)::Vector{String}
    out = ["ADC $k" for k = 1:n]
    for e in _xml_children(root, "AdChName")
        k = something(tryparse(Int64, something(_xml_attr(e, "ID"), "")), -1) + 1
        # (LSL streams: ": LSL 1")
        name = String(strip(lstrip(_xml_text(e, "Name"), [':', ' '])))
        1 <= k <= n && !isempty(name) && !(name in out) && (out[k] = name)
    end
    return out
end

# markers of the events; `counter`: numbers of the samples
function _artinis_events(
    root::EzXML.Node,
    counter::Vector{Int64},
    fs::Float64,
)::DataFrame
    ev = Tuple{Int64, String}[]
    ignored = outside = 0
    for e in _xml_children(root, "Event")
        t = tryparse(Float64, something(_xml_attr(e, "Time"), ""))
        isnothing(t) && continue
        if !(_xml_text(e, "Ignored", "0") in ("0", ""))
            ignored += 1
            continue
        end
        if !(first(counter) <= t <= last(counter))
            outside += 1
            continue
        end
        desc = _xml_text(e, "Description")
        # (index of the sample: lost samples are not in the signal)
        push!(
            ev,
            (
                searchsortedfirst(counter, round(Int64, t)),
                isempty(desc) ? _xml_text(e, "Name") : desc,
            ),
        )
    end
    ignored > 0 && _info("$ignored event$(_pl(ignored)) marked as ignored: not imported")
    outside > 0 && _info("$outside event$(_pl(outside)) outside the signal: not imported")
    sort!(unique!(ev); by = first)
    return DataFrame(
        :type => fill("stim", length(ev)),
        :start => [(e[1] - 1) / fs for e in ev],
        :length => zeros(length(ev)),
        :value => [e[2] for e in ev],
        :channel => [String[] for _ in ev],
    )
end

# optode of a probe: label, stack, receiver (0: a source), source of the stack (0: a detector),
# position (mm)
const _ArtinisOptode =
    @NamedTuple{label::String, stack::Int64, rx::Int64, k::Int64, x::Float64, y::Float64}
const _ArtinisProbe = @NamedTuple{
    src::Vector{_ArtinisOptode},
    det::Vector{_ArtinisOptode},
    pairs::Vector{Tuple{Int64, Int64}},
}

# numbers of the source and the detector in the recording: devices are numbered one after another
_artinis_src_no(lay::NamedTuple, stack::Int64, k::Int64)::Int64 =
    sum(length(lay.sources[i]) for i = 1:(stack - 1); init = 0) + k
_artinis_det_no(lay::NamedTuple, stack::Int64, rx::Int64)::Int64 =
    sum(lay.rx[1:(stack - 1)]) + rx

"""
    _artinis_probe(lay, active)
    _artinis_probe(lay, tpl)

Optodes and source-detector pairs: pairs with a signal (`active`: for each receiver-laser pair) or pairs of the optode template `tpl` (see `_artinis_template()`). Only used optodes are returned.

# Returns

- `NamedTuple`: sources `src` and detectors `det` (label, stack, receiver, source of the stack, position in mm), `pairs` (source, detector)
"""
function _artinis_probe(lay::NamedTuple, active::Vector{Bool})::_ArtinisProbe
    used = [
        (st, k, rx) for st in eachindex(lay.rx) for rx = 1:(lay.rx[st]) for
        k in eachindex(lay.sources[st]) if
        any(l -> active[_artinis_pair(lay, st, rx, l)], lay.sources[st][k])
    ]
    src_id = sort!(unique((st, k) for (st, k, _) in used))
    det_id = sort!(unique((st, rx) for (st, _, rx) in used))
    src = _ArtinisOptode[
        (
            label = "S$(_artinis_src_no(lay, st, k))", stack = st, rx = 0, k = k,
            x = 0.0,
            y = 0.0,
        ) for (st, k) in src_id
    ]
    det = _ArtinisOptode[
        (
            label = "D$(_artinis_det_no(lay, st, rx))", stack = st, rx = rx, k = 0,
            x = 0.0,
            y = 0.0,
        ) for (st, rx) in det_id
    ]
    pairs = Tuple{Int64, Int64}[
        (findfirst(==((st, k)), src_id), findfirst(==((st, rx)), det_id)) for
        (st, k, rx) in used
    ]
    return (src = src, det = det, pairs = pairs)
end
function _artinis_probe(lay::NamedTuple, tpl::NamedTuple)::_ArtinisProbe
    # templates of joined devices number their optodes one after another
    stack(o) = length(lay.rx) == 1 ? 1 : o.dev
    pairs = Tuple{Int64, Int64}[
        (s, d) for (s, d) in tpl.pairs if
        1 <= stack(tpl.src[s]) <= length(lay.rx) &&
            1 <= tpl.src[s].k <= length(lay.sources[stack(tpl.src[s])]) &&
            stack(tpl.det[d]) == stack(tpl.src[s]) &&
            1 <= tpl.det[d].k <= lay.rx[stack(tpl.det[d])]
    ]
    length(pairs) < length(tpl.pairs) && _warn(
        "$(length(tpl.pairs) - length(pairs)) pair(s) of the optode template are not in the data.",
    )
    # (sorted by their numbers)
    key(o) = (stack(o), o.k, o.split)
    src_id = sort!(unique(first.(pairs)); by = k -> key(tpl.src[k]))
    det_id = sort!(unique(last.(pairs)); by = k -> key(tpl.det[k]))
    src = _ArtinisOptode[
        (
            label = "S$(_artinis_src_no(lay, stack(o), o.k))", stack = stack(o), rx = 0,
            k = o.k, x = o.x, y = o.y,
        ) for o in tpl.src[src_id]
    ]
    det = _ArtinisOptode[
        (
            label = "D$(_artinis_det_no(lay, stack(o), o.k))$(o.split)",
            stack = stack(o),
            rx = o.k, k = 0, x = o.x, y = o.y,
        ) for o in tpl.det[det_id]
    ]
    # an optode used at several places of the template without a split character: D1, D1_2, …
    for v in (src, det), k in eachindex(v)
        j = count(i -> v[i].label == v[k].label, 1:(k - 1))
        j > 0 && (v[k] = merge(v[k], (label = "$(v[k].label)_$(j + 1)",)))
    end
    return (
        src = src, det = det,
        pairs = [(findfirst(==(s), src_id), findfirst(==(d), det_id)) for (s, d) in pairs],
    )
end

# wavelengths of the recording: the median wavelengths of the lasers of all used sources
function _artinis_wavelengths(lay::NamedTuple, src::Vector{_ArtinisOptode})::Vector{Float64}
    wl = [sort(lay.lasers[o.stack][lay.sources[o.stack][o.k]]) for o in src]
    n = maximum(length, wl)
    return [round(median(w[k] for w in wl if length(w) == n)) for k = 1:n]
end

# numbers of the optode templates (one per device; 999: a device without optodes)
_artinis_template_ids(root::EzXML.Node)::Vector{String} =
    String.(strip.(EzXML.nodecontent.(_xml_children(root, "OptodeTemplateID"))))

"""
    _artinis_template(root, file_name)

Optode template of a recording: from its header or, if it is not there, from the file with the templates of OxySoft (`file_name`, may be empty).

Optodes belong to groups (sub-templates); their coordinates are multiplied by the scale of the group (mm). The number of a group in the header is its number in the template + 256 × the number of the device (not in old files).

# Returns

- `Union{Nothing, NamedTuple}`: `nothing`: not found; otherwise:
    - `name::String`
    - `src`, `det`: device `dev`, source or receiver of the device `k`, split character `split` (a receiver used at two places: `a`, `b`), position `x` and `y` (mm)
    - `pairs::Vector{Tuple{Int64, Int64}}`: source, detector
"""
function _artinis_template(
    root::EzXML.Node,
    file_name::String,
)::Union{
    Nothing,
    @NamedTuple{
        name::String,
        src::Vector{
            @NamedTuple{dev::Int64, k::Int64, split::String, x::Float64, y::Float64},
        },
        det::Vector{
            @NamedTuple{dev::Int64, k::Int64, split::String, x::Float64, y::Float64},
        },
        pairs::Vector{Tuple{Int64, Int64}},
    },
}
    num(s) = something(tryparse(Float64, s), 0.0)
    id(e) = something(tryparse(Int64, something(_xml_attr(e, "ID"), "")), 0)

    # templates of the devices: (device, template)
    tpl = [(0, t) for t in _xml_children(root, "OptodeTemplate")]
    if isempty(tpl) && !isempty(file_name)
        all_tpl = _xml_find(_xml_root(file_name), "OptodeTemplate")
        for (dev, i) in enumerate(_artinis_template_ids(root))
            k = findfirst(t -> _xml_attr(t, "ID") == i, all_tpl)
            isnothing(k) || push!(tpl, (dev, all_tpl[k]))
        end
    end
    isempty(tpl) && return nothing

    # scale used in the recording: group → mm
    function param(name)
        out = Dict{Int64, Float64}()
        for e in _xml_find(root, name)
            k = tryparse(Int64, something(_xml_attr(e, "IDSubTemplate"), ""))
            isnothing(k) || (out[k] = num(EzXML.nodecontent(e)))
        end
        return out
    end
    # (gradient: small shifts of the transmitters of spatially resolved spectroscopy)
    scale, grad_scale = param("PositionScale"), param("GradientScale")

    T = @NamedTuple{dev::Int64, k::Int64, split::String, x::Float64, y::Float64}
    src, det = T[], T[]
    pairs = Tuple{Int64, Int64}[]
    # right edge of the previous groups
    x0 = 0.0
    for (dev, t) in tpl
        src_id, det_id = Dict{Int64, Int64}(), Dict{Int64, Int64}()
        for g in _xml_children(t, "SubTemplate")
            gid = id(g)
            g_dev = gid >= 256 ? gid ÷ 256 : max(dev, 1)
            mm = get(scale, gid, 0.0)
            mm > 0 || (mm = get(scale, 256 * g_dev + gid, 0.0))
            mm > 0 || (mm = num(_xml_text(g, "DistanceScale")))
            grad = get(grad_scale, gid, get(grad_scale, 256 * g_dev + gid, 0.0))
            xy(e, a) = num(_xml_text(e, a)) * mm + num(_xml_text(e, "grad$a")) * grad
            opt = [
                (e, tx, xy(e, "X"), xy(e, "Y")) for
                (name, tx) in (("RXOptode", false), ("TXOptode", true)) for
                e in _xml_children(g, name)
            ]
            isempty(opt) && continue
            shift = x0 - minimum(o[3] for o in opt)
            for (e, tx, x, y) in opt
                o = (
                    dev = g_dev,
                    k = round(Int64, num(_xml_text(e, tx ? "TX_ID" : "RX_ID"))),
                    split = tx ? "" : _xml_text(e, "SplitCharacter"),
                    x = x + shift, y = y,
                )
                push!(tx ? src : det, o)
                (tx ? src_id : det_id)[id(e)] = length(tx ? src : det)
            end
            x0 = maximum(o[3] for o in opt) + shift + max(mm, 1)
        end
        for c in _xml_children(t, "combination")
            rx = [_xml_content_int(e) for e in _xml_children(c, "RXOptodeID")]
            tx = [_xml_content_int(e) for e in _xml_children(c, "TXOptodeID")]
            # (combinations of several transmitters: calculated values, e.g. the tissue saturation)
            length(rx) == length(tx) == 1 || continue
            haskey(src_id, tx[1]) && haskey(det_id, rx[1]) || continue
            push!(pairs, (src_id[tx[1]], det_id[rx[1]]))
        end
    end
    isempty(pairs) && return nothing
    unique!(pairs)

    # origin: the center of the probe
    cx = sum(extrema(o.x for o in vcat(src, det))) / 2
    cy = sum(extrema(o.y for o in vcat(src, det))) / 2
    center(o) = merge(o, (x = o.x - cx, y = o.y - cy))
    names = [
        something(_xml_attr(t, "name"), "") for
        (_, t) in tpl if !isempty(_xml_children(t, "combination"))
    ]
    return (
        name = join(unique(names), ", "), src = center.(src), det = center.(det),
        pairs = pairs,
    )
end

# whole number in an element (-1: not a number)
_xml_content_int(e::EzXML.Node)::Int64 =
    something(tryparse(Int64, strip(EzXML.nodecontent(e))), -1)
