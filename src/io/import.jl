export import_recording
export detect_format

# ------------------------------------------------------------------------------
# format detection
# ------------------------------------------------------------------------------

# all formats import_recording() can dispatch to
const _FORMATS = (
    :edf, :bdf, :gdf, :bv, :csv, :csv_gz, :set, :npy, :xdf, :nwb, :ncs,
    :fiff, :ft, :snirf, :nirs, :nirx, :duomag, :dtee, :besa, :egi, :curry, :cnt, :ant,
    :nk, :openbci, :artinis, :hitachi, :shimadzu, :boxy,
    :ctf, :kit, :bti, :fil, :artemis123, :alice4, :erplab,
)

# extension → format
const _EXT_FORMAT = Dict{String, Symbol}(
    ".edf"   => :edf,
    ".bdf"   => :bdf,
    ".gdf"   => :gdf,
    ".vhdr"  => :bv,
    ".ahdr"  => :bv,
    ".csv"   => :csv,
    ".set"   => :set,
    ".npy"   => :npy,
    ".xdf"   => :xdf,
    ".nwb"   => :nwb,
    ".ncs"   => :ncs,
    ".fif"   => :fiff,
    ".fiff"  => :fiff,
    ".mat"   => :ft,
    ".snirf" => :snirf,
    ".nirs"  => :nirs,
    ".hdr"   => :nirx,
    ".ascii" => :duomag,
    ".m"     => :duomag,
    ".eef"   => :dtee,
    ".avr"   => :besa,
    ".mul"   => :besa,
    ".raw"   => :egi,
    ".cdt"   => :curry,
    ".cnt"   => :cnt,
    ".21e"   => :nk,
    ".con"   => :kit,
    ".sqd"   => :kit,
    ".res4"  => :ctf,
    ".meg4"  => :ctf,
    ".oxy3"  => :artinis,
    ".oxy4"  => :artinis,
    ".oxy5"  => :artinis,
    ".erp"   => :erplab,
)

# formats whose leading bytes identify them unambiguously: content wins over extension
const _UNIQUE_SIGNATURE = (
    :edf,
    :bdf,
    :gdf,
    :bv,
    :npy,
    :xdf,
    :ncs,
    :fiff,
    :nirx,
    :dtee,
    :besa,
    :egi,
    :cnt,
    :ant,
    :nk,
    :kit,
    :alice4,
    :openbci,
    :artinis,
    :hitachi,
    :shimadzu,
    :boxy,
)

# generic containers → formats that may legitimately use them (extension disambiguates)
const _CONTAINER_FORMATS = Dict{Symbol, Tuple{Vararg{Symbol}}}(
    :mat5  => (:ft, :set, :nirs, :erplab),
    :mat73 => (:ft, :set, :nirs, :erplab),
    :hdf5  => (:nwb, :snirf),
    :gzip  => (:csv_gz,),
    :text  => (:csv, :duomag),
)

const _SIG_DESCRIPTION = Dict{Symbol, String}(
    :mat5    => "a MATLAB v5 MAT-file",
    :mat73   => "a MATLAB v7.3 MAT-file",
    :hdf5    => "an HDF5 file",
    :gzip    => "a gzip-compressed file",
    :text    => "a plain-text file",
    :unknown => "an unrecognized binary file",
)

_hasprefix(buf::AbstractVector{UInt8}, p::AbstractVector{UInt8}) =
    length(buf) >= length(p) && view(buf, 1:length(p)) == p
_hasprefix(buf::AbstractVector{UInt8}, p::String) = _hasprefix(buf, codeunits(p))

# FIFF: big-endian; first tag must be FIFF_FILE_ID (100), FIFFT_ID_STRUCT (31), size 20
_is_fiff_header(buf::AbstractVector{UInt8})::Bool =
    length(buf) >= 12 && ntoh.(reinterpret(Int32, buf[1:12])) == Int32[100, 31, 20]

# gzip-compressed FIFF file (only the beginning is decompressed)
function _is_fiff_gz(file_name::String)::Bool
    return try
        open(
            io -> _is_fiff_header(read(CodecZlib.GzipDecompressorStream(io), 12)),
            file_name,
        )
    catch
        # damaged gzip file
        false
    end
end

"""
    _sniff_format(file_name)
 
Identify file format from its leading bytes. Returns a format symbol, a container symbol (`:mat5`, `:mat73`, `:hdf5`, `:gzip`, `:text`), `:unknown` or `:empty`.
"""
function _sniff_format(file_name::String)::Symbol
    buf = open(io -> read(io, 2056), file_name)
    isempty(buf) && return :empty
    # binary signatures
    _hasprefix(buf, UInt8[0x1f, 0x8b]) && return _is_fiff_gz(file_name) ? :fiff : :gzip
    # EDF/EDF+
    _hasprefix(buf, "0       ") && return :edf
    # BDF/BDF+
    _hasprefix(buf, UInt8[0xff, codeunits("BIOSEMI")...]) && return :bdf
    # GDF 1.x / 2.x
    _hasprefix(buf, "GDF ") && return :gdf
    _hasprefix(buf, UInt8[0x93, codeunits("NUMPY")...]) && return :npy
    _hasprefix(buf, "XDF:") && return :xdf
    hdf5_sig = UInt8[0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a]
    _hasprefix(buf, hdf5_sig) && return :hdf5
    _hasprefix(buf, "MATLAB 5.0 MAT-file") && return :mat5
    # MATLAB 7.3: HDF5 with a 512 B userblock
    _hasprefix(buf, "MATLAB 7.3 MAT-file") && return :mat73
    # HDF5 with a userblock (e.g. JLD2): the signature is at offset 512, 1024 or 2048
    for o in (512, 1024, 2048)
        length(buf) >= o + 8 && buf[(o + 1):(o + 8)] == hdf5_sig && return :hdf5
    end

    # FIFF: first tag
    _is_fiff_header(buf) && return :fiff

    # EGI simple binary: big-endian version (2-7), date, sampling rate, channels
    _is_egi_raw(buf) && return :egi

    # ANT Neuro: RIFF or RF64 container of the form "CNT "
    _is_ant(buf) && return :ant
    # Nihon Kohden: name and version of the system at the start of all files of a recording
    _is_nk(buf) && return :nk
    # Alice 4: native recordings (EDF exports: :edf)
    _is_alice4(buf) && return :alice4
    # Artinis OxySoft: "OXY3", "OXY4" or "OXY5"
    _is_artinis(buf) && return :artinis
    # KIT/Yokogawa/Ricoh: directory of the sections of the file
    _is_kit(buf) && return :kit

    # text-based headers (strip UTF-8 BOM)
    txt = chopprefix(String(buf[1:min(end, 256)]), "\ufeff")
    occursin(r"^Brain ?Vision (Data Exchange|V-Amp Data) Header File", txt) && return :bv
    startswith(txt, "########") && occursin("Neuralynx", txt) && return :ncs
    _is_openbci(buf) && return :openbci
    # Hitachi ETG: header or names of the columns
    _is_hitachi(buf) && return :hitachi
    # Shimadzu (LABNIRS): first line of the header
    _is_shimadzu(buf) && return :shimadzu
    # ISS (BOXY): name of the program
    _is_boxy(buf) && return :boxy
    # Neuroscan continuous data: "Version 3.0", 900-byte header
    length(buf) >= 900 && occursin(r"^Version \d\.\d\0", txt) && return :cnt
    # BESA averaged data (.avr): header line Npts= ... DI= ...
    occursin(r"^Npts=\s*\d+.*\bDI=", txt) && return :besa
    # BESA multiplexed data (.mul): header line TimePoints= ... Channels= ...
    occursin(r"^TimePoints=\s*\d+.*\bChannels=", txt) && return :besa
    # DigiTrack (Elmiko) exam header: XML with an <ElmikoExamFile> root element
    startswith(txt, "<?xml") && occursin("<ElmikoExamFile", txt) && return :dtee
    # NIRx (NIRStar / Aurora) header: INI-style, [GeneralInfo] is the first section
    occursin(r"^\s*\[GeneralInfo\]"m, chopprefix(String(copy(buf)), "\ufeff")) &&
        return :nirx

    return 0x00 in buf ? :unknown : :text
end

"""
    _ext_format(file_name)
 
Map file extension to format symbol (`nothing` if unknown).
"""
function _ext_format(file_name::String)::Union{Nothing, Symbol}
    base, ext = splitext(file_name)
    ext = lowercase(ext)
    if ext == ".gz"
        lowercase(splitext(base)[2]) == ".csv" && return :csv_gz
        _is_fiff_name(file_name) && return :fiff
        return nothing
    end
    return get(_EXT_FORMAT, ext, nothing)
end

"""
    _hdf5_flavor(file_name)
 
Distinguish NWB from SNIRF by inspecting HDF5 root contents. Returns `:nwb`, `:snirf` or `nothing`.
"""
function _hdf5_flavor(file_name::String)::Union{Nothing, Symbol}
    # only the root keys and the root neurodata type (NWB 2.x: "NWBFile") are inspected
    k, nt = try
        HDF5.h5open(file_name, "r") do f
            a = HDF5.attributes(f)
            return (
                keys(f),
                haskey(a, "neurodata_type") ? string(read(a["neurodata_type"])) : "",
            )
        end
    catch
        return nothing
    end
    nt == "NWBFile" && return :nwb
    # SNIRF: required root datasets
    ("formatVersion" in k && any(startswith("nirs"), k)) && return :snirf
    # NWB 1.x: root dataset; NWB 2.x: datasets required by the NWBFile specification
    (
        "nwb_version" in k ||
        all(in(k), ("file_create_date", "identifier", "session_description"))
    ) &&
        return :nwb
    return nothing
end

# file of a recording with another extension (in any letter case; "": none)
function _companion_file(file_name::String, ext::String)::String
    dir, base = splitdir(abspath(file_name))
    name = lowercase(splitext(base)[1] * ext)
    files = readdir(dir)
    k = findfirst(f -> lowercase(f) == name, files)
    return isnothing(k) ? "" : joinpath(dir, files[k])
end

"""
    _sibling_hint(file_name)
 
Suggest the correct companion file when a data/marker file was passed instead of its header.
"""
function _sibling_hint(file_name::String)::String
    base, ext = splitext(file_name)
    ext = lowercase(ext)
    candidates = if ext in (".eeg", ".vmrk", ".dat")
        (".vhdr", ".VHDR", ".ahdr", ".AHDR")
    elseif ext == ".fdt"
        (".set", ".SET")
    elseif ext in (".wl1", ".wl2", ".wl3", ".wl4", ".evt", ".inf", ".tpl", ".set")
        # NIRx data/aux files; note NIRStar also writes a (text) .set settings file
        (".hdr", ".HDR")
    elseif ext in (".1", ".evx")
        # DigiTrack signal / event files
        (".eef", ".EEF")
    else
        ()
    end
    for c in candidates
        isfile(base * c) && return " Did you mean $(base * c)?"
    end
    return ""
end

"""
    detect_format(file_name)

Determine file format using content signature first and extension second.

- unique signature (EDF, BDF, GDF, BrainVision, NPY, XDF, NCS, FIFF (also gzip-compressed), NIRx, DigiTrack `.eef`, BESA, EGI simple binary, Neuroscan, ANT Neuro, Nihon Kohden, KIT, Alice 4, OpenBCI, Artinis, Hitachi, Shimadzu, BOXY): content wins; warns if extension disagrees
- a folder containing a DigiTrack `.eef` file: `:dtee`; an EGI MFF folder (`info.xml`, `signal1.bin`): `:egi`; a CTF folder (`.ds`): `:ctf`; a BTi/4D folder (signal file and `config`): `:bti`; a folder of a native Alice 4 recording: `:alice4`
- a file of a Curry recording (`.cdt`, `.dat`, `.dap`, `.rs3`, `.cdt.dpa`, …) with its parameter file: `:curry`
- a file of a CTF dataset (`.res4`, `.meg4`), a BTi/4D signal file with `config`, a FIL OPM-MEG file (`*_meg.bin` with `*_channels.tsv` and `*_meg.json`), an ARTEMIS123 file (`.bin` with its `.txt` header): `:ctf`, `:bti`, `:fil`, `:artemis123`
- HDF5: NWB/SNIRF identified by content when possible, otherwise by extension
- MATLAB / gzip / text containers: extension picks the format, but must be compatible with the container
- no conclusive signature: falls back to extension (with a warning if the format should have been recognizable)

# Arguments

- `file_name::String`

# Returns

- `ext_fmt::Symbol`

# See also

`import_recording()`
"""
function detect_format(file_name::String)::Symbol
    # a folder: EGI MFF recording, CTF dataset, DigiTrack exam (e.g. an exported .dtEE folder) with
    # an .eef header, BTi or Alice 4 recording
    if isdir(file_name)
        _is_mff(file_name) && return :egi
        isnothing(_ctf_dataset(file_name)) || return :ctf
        any(f -> lowercase(splitext(f)[2]) == ".eef", readdir(file_name)) && return :dtee
        isempty(_bti_files(file_name)) || return :bti
        isempty(_alice4_files(file_name)) || return :alice4
        throw(ArgumentError("Cannot determine the format of folder $file_name."))
    end
    # Curry: the signal has no signature, but it has a parameter file
    isnothing(_curry_files(file_name)) || return :curry
    # other formats identified by the companion files
    isnothing(_ctf_dataset(file_name)) || return :ctf
    _is_fil(file_name) && return :fil
    _is_artemis123(file_name) && return :artemis123
    _is_bti(file_name) && return :bti
    sig = _sniff_format(file_name)
    sig === :empty && throw(ArgumentError("File $file_name is empty."))
    ext_fmt = _ext_format(file_name)

    if sig in _UNIQUE_SIGNATURE
        # (.cnt: Neuroscan and ANT Neuro; .csv: also OpenBCI and Hitachi)
        ext_fmt !== nothing && ext_fmt !== sig &&
            !((ext_fmt, sig) in ((:cnt, :ant), (:csv, :openbci), (:csv, :hitachi))) &&
            @warn "$file_name has a :$ext_fmt extension, but its contents are :$sig. Importing as :$sig."
        return sig
    end

    if sig === :hdf5
        flavor = _hdf5_flavor(file_name)
        if flavor !== nothing
            ext_fmt !== nothing && ext_fmt !== flavor &&
                @warn "$file_name has a :$ext_fmt extension, but its contents are :$flavor. Importing as :$flavor."
            return flavor
        end
    end

    allowed = get(_CONTAINER_FORMATS, sig, ())
    ext_fmt in allowed && return ext_fmt

    # content is inconclusive (text or unknown binary): trust the extension
    if ext_fmt !== nothing && sig in (:text, :unknown)
        ext_fmt === :duomag ||
            @warn "Contents of $file_name do not match the expected :$ext_fmt signature (detected: $(_SIG_DESCRIPTION[sig])). Trying the :$ext_fmt importer anyway."
        return ext_fmt
    end

    desc = _SIG_DESCRIPTION[sig]
    msg = if ext_fmt === nothing
        "Cannot determine the format of $file_name (contents: $desc)."
    else
        "File $file_name has a :$ext_fmt extension, but its contents are $desc."
    end
    isempty(allowed) || (
        msg *= " Possible formats: $(join(":" .* string.(allowed), ", ")); pass `format` explicitly."
    )
    return throw(ArgumentError(msg * _sibling_hint(file_name)))
end

"""
    import_recording(file_name; <keyword arguments>)

Load a recording file and return a `NeuroAnalyzer.NEURO` object.
 
This is a meta-function: it detects the file format and delegates to the appropriate `import_*()` function. Detection inspects the file contents (magic bytes / header signature) first and the extension second, so misnamed or extensionless files are handled where the format is identifiable. A warning is shown if the extension and contents disagree. The signal data type (EEG, MEG, fNIRS, …) is auto-detected where possible and stored in `obj.header.recording[:data_type]`.

Supported formats:
 
|             Format             |    Extension(s)   |   `format`  | Content detection             |
| ------------------------------ | ----------------- | ----------- | ----------------------------- |
| EDF / EDF+                     | `.edf`            | `:edf`      | yes                           |
| BDF / BDF+                     | `.bdf`            | `:bdf`      | yes                           |
| GDF                            | `.gdf`            | `:gdf`      | yes                           |
| BrainVision                    | `.vhdr`, `.ahdr`  | `:bv`       | yes                           |
| CSV                            | `.csv`            | `:csv`      | text only                     |
| CSV (gzip-compressed)          | `.csv.gz`         | `:csv_gz`   | gzip only                     |
| EEGLAB dataset                 | `.set`            | `:set`      | MAT-file only                 |
| ERPLAB ERPset (averages)       | `.erp`            | `:erplab`   | MAT-file only                 |
| MNE NumPy array                | `.npy`            | `:npy`      | yes                           |
| Extensible Data Format         | `.xdf`            | `:xdf`      | yes                           |
| Neurodata Without Borders      | `.nwb`            | `:nwb`      | yes                           |
| Neuralynx CSC                  | `.ncs`            | `:ncs`      | yes                           |
| Neuromag FIFF                  | `.fif`, `.fiff`   | `:fiff`     | yes                           |
| Neuromag FIFF (gzip-compressed) | `.fif.gz`, `.fiff.gz` | `:fiff` | yes                          |
| FieldTrip MATLAB               | `.mat`            | `:ft`       | MAT-file only                 |
| SNIRF                          | `.snirf`          | `:snirf`    | yes                           |
| NIRS                           | `.nirs`           | `:nirs`     | MAT-file only                 |
| NIRx (NIRStar / Aurora)        | `.hdr`            | `:nirx`     | yes                           |
| Artinis OxySoft (fNIRS)        | `.oxy3`, `.oxy4`, `.oxy5` | `:artinis` | yes                    |
| Hitachi ETG (fNIRS)            | `.csv`            | `:hitachi`  | yes                           |
| Shimadzu LABNIRS (fNIRS)       | `.txt`            | `:shimadzu` | yes                           |
| ISS BOXY (fNIRS)               | `.txt`            | `:boxy`     | yes                           |
| DuoMAG TMS MEP                 | `.ascii`, `.m`    | `:duomag`   | no                            |
| DigiTrack (Elmiko) exam        | `.eef`, folder    | `:dtee`     | yes                           |
| BESA ASCII data                | `.avr`, `.mul`    | `:besa`     | yes                           |
| EGI MFF                        | `.mff` folder     | `:egi`      | yes                           |
| EGI simple binary              | `.raw`            | `:egi`      | yes                           |
| Neuroscan CNT                  | `.cnt`            | `:cnt`      | yes                           |
| ANT Neuro (eego, EEProbe)      | `.cnt`            | `:ant`      | yes                           |
| Nihon Kohden                   | `.eeg`            | `:nk`       | yes                           |
| OpenBCI GUI                    | `.txt`, `.csv`    | `:openbci`  | yes                           |
| Compumedics Curry 7            | `.dat`, `.dap`    | `:curry`    | parameter file (`.dap`)       |
| Compumedics Curry 8/9          | `.cdt`            | `:curry`    | parameter file (`.cdt.dpa`)   |
| Alice 4 (native)               | `.001`, …, folder | `:alice4`   | yes                           |
| CTF MEG                        | `.ds` folder      | `:ctf`      | files of the dataset          |
| KIT / Yokogawa / Ricoh MEG     | `.con`, `.sqd`    | `:kit`      | yes                           |
| BTi / 4D MEG                   | folder            | `:bti`      | header and `config`           |
| FIL OPM-MEG                    | `_meg.bin`        | `:fil`      | BIDS sidecars                 |
| ARTEMIS123 MEG                 | `.bin`            | `:artemis123` | header (`.txt`)             |

ERPsets of ERPLAB contain the averages of several bins: the first one is imported; `import_erpset()` imports all of them.

A DigiTrack exam may be given as its `.eef` header file or as the folder containing it (e.g. an exported `.dtEE` folder).

"MAT-file only" / "text only" means the container is verified, but the extension (or `format`) decides which importer is used.

Channel labels are normalized on import (`clean_labels = true`, EEG and MEG formats):

- numbered channels of MEG systems (MEG, EEG, EOG, ECG, EMG, STI, MISC, … with a ≥ 3-digit number): exactly one space between the prefix and the number; leading zeros are kept (`"MEG0113"` → `"MEG 0113"`)
- format prefixes before a channel name are removed (`"EEG Fp1"`, `"EDF C3"` → `"Fp1"`, `"C3"`)
- duplicated type prefixes are merged (`"EOG EOG"` → `"EOG"`, `"ECG EKG"` → `"ECG"`)
- trailing padding dots are removed (`"Fc5."` → `"FC5"`)
- reference suffixes are removed (`"FP1-REF"`, `"C3-LE"` → `"Fp1"`, `"C3"`)
- standard 10-20 / 10-10 names get the standard capitalization (`"FP1"` → `"Fp1"`, `"CZ"` → `"Cz"`)

Labels that would become identical after cleaning keep their original form.

Sampling rates are stored as integers. A non-integer rate is converted on import: if `k × fs` is an integer for some `k ≤ 16`, the data are upsampled exactly by `k` (e.g. NIRx 12.5 Hz → 25 Hz, keeping the original samples); otherwise they are resampled to the nearest integer rate. Rates within 0.01% of an integer (e.g. estimated from time stamps) are only rounded.
 

# Arguments

 
- `file_name::String`: name of the file to load
- `detect_type::Bool=true`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see below)
- `type::Union{Nothing, Symbol}=nothing`: data type for FieldTrip (`.mat`) files, where auto-detection is not possible; one of `:eeg`, `:meg`, `:nirs`, `:events`
- `sampling_rate::Union{Nothing, Int64}=nothing`: sampling rate for `.npy` files, which store only raw signal data with no embedded metadata
- `n::Int64=0`: subject index to extract from multi-subject SNIRF files
- `format::Union{Nothing, Symbol}=nothing`: force a specific format (see table), skipping detection
- `series::Union{Nothing, String}=nothing`: signal of NWB files with several series (path or name, see `nwb_series()`); `nothing`: the first `ElectricalSeries`
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60), saved in the header, for the formats that do not store it (all except FIFF, SNIRF, NIRS, NIRx, Artinis, Hitachi, DuoMAG, BTi/4D, FIL OPM-MEG)
 

# Returns

 
- `NeuroAnalyzer.NEURO`: for EEG, MEG, and fNIRS data
- `DataFrame`: when `type = :events` (FieldTrip `.mat` files)

# See also

`detect_format()`, `export_recording()`, `load_neuro()`

# Examples

```julia
# the format is detected
eeg = import_recording("recording.edf")
# arguments of the importer
eeg = import_recording("recording.edf"; detect_type = false)
```
"""
function import_recording(
    file_name::String;
    detect_type::Bool = true,
    clean_labels::Bool = true,
    type::Union{Nothing, Symbol} = nothing,
    sampling_rate::Union{Nothing, Int64} = nothing,
    n::Int64 = 0,
    format::Union{Nothing, Symbol} = nothing,
    series::Union{Nothing, String} = nothing,
    line_frequency::Real = 50,
)::Union{NA.NEURO, DataFrame}
    # validate (folders: DigiTrack exams, EGI MFF, CTF, BTi, Alice 4)
    (isfile(file_name) || isdir(file_name)) ||
        throw(ArgumentError("File $file_name cannot be loaded."))

    fmt = if format === nothing
        detect_format(file_name)
    else
        format in _FORMATS || throw(
            ArgumentError(
                "Unknown format :$format. Must be one of: $(join(":" .* string.(_FORMATS), ", ")).",
            ),
        )
        format
    end

    # invokelatest(): only the importer of this format is compiled, not all of them
    fmt === :edf &&
        return Base.invokelatest(
            import_edf,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :bdf &&
        return Base.invokelatest(
            import_bdf,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :gdf &&
        return Base.invokelatest(
            import_gdf,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :bv &&
        return Base.invokelatest(
            import_bv,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt in (:csv, :csv_gz) &&
        return Base.invokelatest(
            import_csv,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :set &&
        return Base.invokelatest(
            import_set,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    if fmt === :erplab
        a = Base.invokelatest(
            import_erpset,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
        length(a) > 1 && _info(
            "$file_name contains $(length(a)) bins; returned: $(repr(a[1].epochs.condition[1])) (all bins: import_erpset())",
        )
        return a[1]
    end
    # .npy stores raw signal data only - sampling rate must be supplied
    if fmt === :npy
        isnothing(sampling_rate) &&
            throw(ArgumentError("sampling_rate must be specified for NPY files."))
        return Base.invokelatest(
            import_npy,
            file_name;
            sampling_rate = sampling_rate,
            line_frequency = line_frequency,
        )
    end
    fmt === :xdf && return Base.invokelatest(
        import_xdf,
        file_name;
        detect_type = detect_type,
        clean_labels = clean_labels,
        line_frequency = line_frequency,
    )
    fmt === :nwb && return Base.invokelatest(
        import_nwb,
        file_name;
        detect_type = detect_type,
        series = series,
        line_frequency = line_frequency,
    )
    fmt === :ncs &&
        return Base.invokelatest(import_ncs, file_name; line_frequency = line_frequency)
    fmt === :fiff &&
        return Base.invokelatest(import_fiff, file_name; clean_labels = clean_labels)
    # FieldTrip requires explicit type hint - auto-detection is not possible
    if fmt === :ft
        isnothing(type) && throw(
            ArgumentError(
                "type must be specified for FieldTrip files (:eeg, :ecog, :ieeg, :seeg, :meg, :nirs or :events).",
            ),
        )
        return Base.invokelatest(
            import_ft,
            file_name;
            type = type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    end
    fmt === :snirf && return Base.invokelatest(import_snirf, file_name; n)
    fmt === :nirs && return Base.invokelatest(import_nirs, file_name)
    fmt === :nirx && return Base.invokelatest(import_nirx, file_name)
    fmt === :artinis && return Base.invokelatest(import_artinis, file_name)
    fmt === :hitachi && return Base.invokelatest(import_hitachi, file_name)
    fmt === :shimadzu && return Base.invokelatest(import_shimadzu, file_name)
    fmt === :boxy && return Base.invokelatest(import_boxy, file_name)
    fmt === :duomag && return Base.invokelatest(import_duomag, file_name)
    fmt === :dtee &&
        return Base.invokelatest(import_dtee,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )

    fmt === :besa &&
        return Base.invokelatest(
            import_besa,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :egi &&
        return Base.invokelatest(
            import_egi,
            file_name;
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :cnt &&
        return Base.invokelatest(
            import_cnt,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :ant &&
        return Base.invokelatest(
            import_ant,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :nk &&
        return Base.invokelatest(
            import_nk,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :openbci &&
        return Base.invokelatest(
            import_openbci,
            file_name;
            line_frequency = line_frequency,
        )
    fmt === :curry &&
        return Base.invokelatest(
            import_curry,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )

    fmt === :alice4 &&
        return Base.invokelatest(
            import_alice4,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :ctf &&
        return Base.invokelatest(
            import_ctf,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :kit &&
        return Base.invokelatest(
            import_kit,
            file_name;
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )
    fmt === :bti &&
        return Base.invokelatest(
            import_bti,
            file_name;
            detect_type = detect_type,
            clean_labels = clean_labels,
        )
    fmt === :fil &&
        return Base.invokelatest(import_fil, file_name; clean_labels = clean_labels)
    fmt === :artemis123 &&
        return Base.invokelatest(
            import_artemis123,
            file_name;
            clean_labels = clean_labels,
            line_frequency = line_frequency,
        )

    # unreachable: every member of _FORMATS is handled above
    return throw(ErrorException("Internal error: unhandled format :$fmt."))
end
