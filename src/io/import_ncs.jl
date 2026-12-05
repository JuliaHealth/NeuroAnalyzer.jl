export import_ncs

"""
    import_ncs(file_name)

Load a Neuralynx Continuously Sampled Channels (CSC/NCS) file and return a
`NeuroAnalyzer.NEURO` object.

NCS files have a fixed 16 KiB text header followed by data blocks of 1044 bytes each. Each block contains a timestamp, channel number, sampling frequency, valid sample count, and 512 Int16 samples. Blocks with fewer than 512 valid samples are handled correctly.

# Arguments

- `file_name::String`: path to the `.ncs` file
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`
"""
function import_ncs(file_name::String; line_frequency::Real = 50)::NeuroAnalyzer.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :ncs ||
        throw(ArgumentError("$file_name is not an NCS file."))

    file_type = "CSC"

    # fixed layout constants (Neuralynx NCS specification)
    HEADER_SIZE = 16 * 1024 # 16 KiB ASCII header
    SAMPLES_PER_BLOCK = 512
    BLOCK_SIZE = 8 + 4 + 4 + 4 + SAMPLES_PER_BLOCK * 2 # = 1044 bytes

    # ------------------------------------------------------------------ #
    # parse ASCII header                                                 #
    # ------------------------------------------------------------------ #
    ADBitVolts = 1.0
    sampling_rate = nothing
    ADChannel = nothing
    ADGain = 1.0
    AmpGain = 1.0
    AmpLowCut = 0.0
    AmpHiCut = 0.0

    qwTimeStamp = Int64[]
    dwChannelNumber = Int64[]
    dwSampleFreq = Int64[]
    dwNumValidSamples = Int64[]
    raw_samples = Int16[]

    open(file_name, "r") do fid

        # parse 16 KiB text header
        header = split(_vint2str(_fread(fid, HEADER_SIZE, :c)), r"\r?\n")
        # "-Key Value": strip only the leading dash (values may be negative)
        header = [lstrip(strip(l), '-') for l in header]
        Base.filter!(l -> !isempty(l) && l[1] != '#', header)
        header = split.(header)

        for h in header
            if length(h) == 2
                h[1] == "ADBitVolts" && (ADBitVolts = parse(Float64, h[2]))
                h[1] == "SamplingFrequency" &&
                    (sampling_rate = round(Int64, parse(Float64, h[2])))
                h[1] == "ADChannel" && (ADChannel = parse(Int64, h[2]))
                h[1] == "ADGain" && (ADGain = parse(Float64, h[2]))
                h[1] == "AmpGain" && (AmpGain = parse(Float64, h[2]))
                h[1] == "AmpLowCut" && (AmpLowCut = parse(Float64, h[2]))
                h[1] == "AmpHiCut" && (AmpHiCut = parse(Float64, h[2]))
            end
        end

        isnothing(sampling_rate) &&
            throw(ArgumentError("NCS header in $file_name is missing SamplingFrequency."))

        # ------------------------------------------------------------ #
        # read data blocks                                             #
        # ------------------------------------------------------------ #
        data_size = filesize(file_name) - HEADER_SIZE
        n_blocks = div(data_size, BLOCK_SIZE)

        for _ = 1:n_blocks
            push!(qwTimeStamp, _fread(fid, 1, :ui64))
            push!(dwChannelNumber, _fread(fid, 1, :ui32))
            push!(dwSampleFreq, _fread(fid, 1, :ui32))
            n_valid = _fread(fid, 1, :ui32)
            push!(dwNumValidSamples, n_valid)

            buf = UInt8[]
            readbytes!(fid, buf, SAMPLES_PER_BLOCK * 2)
            samples = map(ltoh, reinterpret(Int16, buf))
            # a block never holds more than 512 samples
            append!(raw_samples, samples[1:clamp(n_valid, 0, length(samples))])
        end
    end
    # file closed here in all cases

    # ------------------------------------------------------------------ #
    # scale to μV                                                        #
    # ------------------------------------------------------------------ #
    gain = ADBitVolts * 1.0e6   # ADC LSB → μV
    data = reshape(Float64.(raw_samples) .* gain, 1, length(raw_samples), 1)

    ch_n = length(unique(dwChannelNumber))
    ch_n > 1 && _warn(
        "Multi-channel NCS files are not implemented yet; " *
        "please send this file to adam.wysokinski@neuroanalyzer.org",
    )

    # use ADChannel number in label; fall back to "Ch0" if header was absent
    clabels = [isnothing(ADChannel) ? "Ch0" : "Ch$ADChannel"]
    ch_type = repeat(["ieeg"], ch_n)
    units = [_ch_units(ch_type[idx]) for idx = 1:ch_n]  # "μV" for ieeg

    filter_str =
        (AmpLowCut != 0 && AmpHiCut != 0) ?
        "HP: $AmpLowCut Hz, LP: $AmpHiCut Hz" : ""

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    # -------------------------------------------------------------------- #
    # time axes (6-digit precision - NCS timestamps are microsecond-based) #
    # -------------------------------------------------------------------- #
    n_samples = size(data, 2) * size(data, 3)
    time_pts = _time_axis(n_samples, sampling_rate)
    epoch_time =
        _time_axis(size(data, 2), sampling_rate)

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                              #
    # ------------------------------------------------------------------ #
    file_size_mb = round(filesize(file_name) / 1024^2; digits = 2)

    s = _create_subject(;
        id = "",
        first_name = "",
        middle_name = "",
        last_name = "",
        head_circumference = -1,
        handedness = "",
        weight = -1,
        height = -1,
    )
    r = _create_recording_eeg(;
        data_type = "ieeg",
        file_name = file_name,
        file_size_mb = file_size_mb,
        file_type = file_type,
        recording = "",
        recording_date = "",
        recording_time = "",
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = "",
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = isempty(filter_str) ? repeat([""], ch_n) :
                       repeat([filter_str], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = ones(ch_n),
        bad_channels = zeros(Bool, ch_n),
    )
    hdr = _create_header(;
        subject = s, recording = r, notes = _header_notes("Filter" => filter_str),
    )

    locs = _initialize_locs()
    obj = NeuroAnalyzer.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    _initialize_locs!(obj)

    _info(
        "Imported: " *
        uppercase(obj.header.recording[:data_type]) *
        " ($(nchannels(obj)) × $(epoch_len(obj)) × $(nepochs(obj))" *
        "; $(round(obj.time_pts[end], digits = 2)) s)",
    )

    return obj
end
