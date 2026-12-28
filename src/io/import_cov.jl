export import_cov
export export_cov

# NeuroAnalyzer units of the channel types: factor from SI (V, T, T/m) and unit
const _NA_UNIT =
    Dict("eeg" => (1e6, "μV"), "mag" => (1e15, "fT"), "grad" => (1e13, "fT/cm"))

# factor and unit of a channel: gradiometers measuring the field difference in T (axial: CTF,
# Magnes, KIT; unit of the channel in ch_info) are in fT
function _na_unit(type::String, ch = nothing)::Tuple{Float64, String}
    !isnothing(ch) && type == "grad" && ch.unit == 112 && return _NA_UNIT["mag"]
    return get(_NA_UNIT, type, (1.0, ""))
end
# factor from SI of a channel in the NeuroAnalyzer unit u (of its type if there is no unit)
_na_factor(u::String, type::String)::Float64 =
    get(
        Dict("μV" => 1e6, "fT" => 1e15, "fT/cm" => 1e13),
        u,
        get(_NA_UNIT, type, (1.0, ""))[1],
    )

# channel type from a Neuromag/MNE-Python channel name (MEG xxx1: magnetometer, xxx2/xxx3:
# gradiometer; EEG xxx: EEG)
function _type_from_name(l::String)::String
    startswith(l, "EEG") && return "eeg"
    m = match(r"^MEG\s?\d{3}(\d)$", l)
    isnothing(m) || return m[1] == "1" ? "mag" : "grad"
    return "other"
end

"""
    import_cov(file_name; <keyword arguments>)

Load a noise covariance matrix of MNE-Python (`*-cov.fif`, `compute_covariance()`, `compute_raw_covariance()`) and return a `NeuroAnalyzer.NOISECOV` object, converted to the units of NeuroAnalyzer (μV², fT², (fT/cm)²).

The file stores the channel names only; channel types are taken from a FIFF measurement file (`info`) or from the Neuromag/MNE-Python channel names (`MEG xxx1`: magnetometer, `MEG xxx2`, `MEG xxx3`: gradiometer, `EEG xxx`: EEG); other channels are kept in SI units. Projections and eigenvectors of the file are not read.

# Arguments

- `file_name::String`: name of the file to load (`.fif`, `.fif.gz`)
- `info::Union{Nothing, String}=nothing`: FIFF measurement file with the channels (types)

# Returns

- `NeuroAnalyzer.NOISECOV`

# See also

`export_cov()`, `noise_cov()`, `inverse_operator()`
"""
function import_cov(file_name::String; info::Union{Nothing, String} = nothing)::NA.NOISECOV
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    _is_fiff_name(file_name) ||
        throw(ArgumentError("$file_name is not a FIFF file (.fif, .fif.gz)."))
    _, _, _, fo = _fiff_read_tags(file_name)
    g(t) = _fiff_get(fo, t; block = "mne_cov")
    dim = g("mne_cov_dim")
    isnothing(dim) && throw(ArgumentError("$file_name contains no covariance matrix."))
    n = Int(first(dim))
    names = _fiff_name_list(g("mne_row_names"))
    length(names) == n || throw(
        ArgumentError("$file_name: $(length(names)) channel names for a $n × $n matrix."),
    )
    full = g("mne_cov")
    diag = g("mne_cov_diag")
    c = zeros(n, n)
    if !isnothing(full)
        v = Float64.(vec(full))
        length(v) == n * (n + 1) ÷ 2 ||
            throw(ArgumentError("$file_name: corrupted covariance matrix."))
        # lower triangle, row by row
        k = 0
        for i = 1:n, j = 1:i
            k += 1
            c[i, j] = v[k]
            c[j, i] = v[k]
        end
    elseif !isnothing(diag)
        c[LinearAlgebra.diagind(c)] = Float64.(vec(diag))
    else
        throw(ArgumentError("$file_name contains no covariance data."))
    end

    # channel types and units
    d_ch = Dict{String, Any}()
    types = if isnothing(info)
        _type_from_name.(names)
    else
        fs, _, _ = load_fiff(info; read_data = false)
        mi = fs[:meas_info]
        d_ch = Dict{String, Any}(
            String(l) => ch for (l, ch) in zip(mi[:ch_names], mi[:ch_info])
        )
        d = Dict(
            String(l) => _fwd_channel_type(ch, String(l)) for
            (l, ch) in zip(mi[:ch_names], mi[:ch_info])
        )
        [get(d, l, _type_from_name(l)) for l in names]
    end
    na = [_na_unit(t, get(d_ch, l, nothing)) for (l, t) in zip(names, types)]
    s = first.(na)
    c = c .* s .* s'
    units = last.(na)

    nf = g("mne_cov_nfree")
    meth = g("mne_cov_method")
    bads = _fiff_name_list(_fiff_get(fo, "mne_ch_name_list"; block = "bad_channels"))
    _info(
        "Imported: noise covariance, $n channels ($(join(["$t: $(count(==(t), types))" for t in unique(types)], ", ")))",
    )
    return NA.NOISECOV(
        c,
        names,
        types,
        units,
        isnothing(nf) ? 0 : Int64(first(nf)),
        :imported,
        0.0,
        0.0,
        Dict{Symbol, Any}(
            :file_name => file_name,
            :method => isnothing(meth) ? "" : String(meth),
            :bads => bads,
        ),
        String[],
    )
end

"""
    export_cov(file_name, nc; <keyword arguments>)

Save a noise covariance matrix (`noise_cov()`, `import_cov()`) as a FIFF file of MNE-Python (`*-cov.fif`, read by `mne.read_cov()`), converted to SI units (V², T², (T/m)²).

# Arguments

- `file_name::String`: name of the file to save (`*-cov.fif`)
- `nc::NeuroAnalyzer.NOISECOV`
- `overwrite::Bool=false`: overwrite an existing file

# Returns

- `Nothing`

# See also

`export_bem()`, `export_fwd()`, `export_inv()`, `export_src()`, `export_stc()`, `export_trans()`, `import_cov()`
"""
function export_cov(file_name::String, nc::NA.NOISECOV; overwrite::Bool = false)::Nothing
    lowercase(splitext(file_name)[2]) in (".fif", ".fiff") ||
        throw(ArgumentError("file_name must have the .fif extension."))
    !overwrite && isfile(file_name) &&
        throw(
            ArgumentError(
                "File $file_name cannot be saved, to overwrite use overwrite=true.",
            ),
        )
    n = length(nc.labels)
    s = [1 / _na_factor(u, t) for (u, t) in zip(nc.units, nc.channel_type)]
    c = nc.cov .* s .* s'
    v = Float64[c[i, j] for i = 1:n for j = 1:i]
    tag(x) = _find_fiff_tag(x)
    machid = (rand(Int32), rand(Int32))
    t_id = (Int32(round(Int64, datetime2unix(Dates.now(Dates.UTC)))), Int32(0))
    open(file_name, "w") do io
        _fiff_start_file(io, machid, t_id)
        _fiff_start_block(io, _find_fiff_block("mne_cov"))
        _fiff_write_int(io, tag("mne_cov_kind"), 1)
        _fiff_write_int(io, tag("mne_cov_dim"), n)
        nc.nfree > 0 && _fiff_write_int(io, tag("mne_cov_nfree"), nc.nfree)
        _fiff_write_name_list(io, tag("mne_row_names"), nc.labels)
        _fiff_write_double(io, tag("mne_cov"), v)
        bads = String.(get(nc.header, :bads, String[]))
        if !isempty(bads)
            _fiff_start_block(io, _find_fiff_block("bad_channels"))
            _fiff_write_name_list(io, tag("mne_ch_name_list"), bads)
            _fiff_end_block(io, _find_fiff_block("bad_channels"))
        end
        _fiff_write_string(
            io,
            tag("mne_cov_method"),
            nc.method === :ledoit_wolf ? "ledoit_wolf" : "empirical",
        )
        _fiff_end_block(io, _find_fiff_block("mne_cov"))
        return _fiff_end_file(io)
    end
    _info("Saved: noise covariance ($n channels) to $file_name")
    return nothing
end
