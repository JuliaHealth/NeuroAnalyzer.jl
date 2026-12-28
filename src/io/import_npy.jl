export import_npy

"""
    import_npy(file_name; <keyword arguments>)

Load NPY file (exported from MNE) and return `NeuroAnalyzer.NEURO` object. Data type and channel types are set as EEG.

The array has the shape of the data of MNE-Python objects (`get_data()`): channels × samples (continuous signal) or epochs × channels × samples (epochs, starting at 0 s); a 1-D array is one channel.

# Arguments

- `file_name::String`: name of the file to load
- `sampling_rate::Int64`: NPY file contains only signal data, therefore its sampling rate must be provided upon importing
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`import_recording()`
"""
function import_npy(
    file_name::String;
    sampling_rate::Int64,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    isfile(file_name) || throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :npy ||
        throw(ArgumentError("$file_name is not an NPY file."))
    sampling_rate >= 1 || throw(ArgumentError("Sampling rate must be ≥ 1."))

    file_type = "NPY"

    data = npzread(file_name)
    ndims(data) in (1, 2, 3) ||
        throw(
            ArgumentError(
                "$file_name must contain a 1-D (samples), 2-D (channels × samples) or 3-D (epochs × channels × samples) array.",
            ),
        )
    isempty(data) && throw(ArgumentError("$file_name contains no data."))
    data = if ndims(data) == 3
        permutedims(_f64(data), (2, 3, 1))
    else
        reshape(_f64(data), ndims(data) == 1 ? 1 : size(data, 1), :, 1)
    end
    ch_n = size(data, 1)
    clabels = String[]
    for idx = 1:ch_n
        push!(clabels, "ch_$idx")
    end

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    time_pts = _time_axis(size(data, 2) * size(data, 3), sampling_rate)
    epoch_time = _time_axis(size(data, 2), sampling_rate)

    data_type = "eeg"

    s = _create_subject(;
        id = "",
        first_name = "",
        middle_name = "",
        last_name = "",
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        handedness = "",
        weight = -1,
        height = -1,
    )
    r = _create_recording_eeg(;
        data_type = data_type,
        file_name = file_name,
        file_type = file_type,
        recording = "",
        recording_date = "",
        recording_time = "",
        channel_type = repeat(["eeg"], ch_n),
        channel_order = _sort_channels(repeat(["eeg"], ch_n)),
        reference = "",
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = repeat(["μV"], ch_n),
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = repeat([1.0], ch_n),
        bad_channels = zeros(Bool, ch_n),
    )

    hdr = _create_header(; subject = s, recording = r)

    history = String[]

    locs = _initialize_locs()
    obj = NA.NEURO(hdr, history, markers, locs, time_pts, epoch_time, data)
    _initialize_locs!(obj)

    _imported(obj)

    return obj
end
