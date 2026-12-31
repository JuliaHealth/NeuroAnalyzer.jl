export create_object
export create_time
export create_time!
export create_data
export create_data!

"""
    create_object(; <keyword arguments>)

Create an empty `NeuroAnalyzer.NEURO` object of the specified data type.

All data, time, and header fields are initialized to empty/zero values. Use `create_data!` to populate with signal data and `create_time!` to set the sampling rate and build time vectors.

# Arguments

- `data_type::String`: data type of the new object (must be a recognized type)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`create_data()`, `create_time()`, `append_channel()`

# Examples

```julia
obj = create_object(; data_type = "eeg")
obj = create_data(obj; data = randn(2, 2560, 1), fs = 256, type = "eeg")
```
"""
function create_object(; data_type::String)::NA.NEURO
    # validate
    _check_var(data_type, _DATA_TYPES, "data_type")

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    time_pts = Float64[]
    ep_time  = Float64[]
    data     = Array{Float64, 3}(undef, 0, 0, 0)

    s = _create_subject(;
        id = "",
        first_name = "",
        middle_name = "",
        last_name = "",
        handedness = "",
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        weight = -1,
        height = -1,
    )

    # common fields shared by most recording types
    _common = (
        file_name = "",
        file_type = "",
        recording = "",
        recording_date = "",
        recording_time = "",
        channel_type = String[],
        channel_order = Int64[],
        clabels = String[],
        units = String[],
        sampling_rate = 0,
        bad_channels = Bool[],
    )

    # (averages: fields of channels of other types are added with the channels)
    if data_type in _EEG_LIKE_DATA || data_type == "avg"
        r = _create_recording_eeg_like(;
            data_type = data_type,
            _common...,
            reference = "",
            transducers = String[],
            prefiltering = String[],
            line_frequency = 50,
            gain = Float64[],
        )
    elseif data_type in _MEG_LIKE_DATA
        r = _create_recording_meg(;
            data_type = data_type,
            _common...,
            reference = "",
            prefiltering = String[],
            line_frequency = 50,
            magnetometers = Int[],
            gradiometers = Int[],
            coil_type = String[],
            ssp_labels = String[],
            ssp_channels = Bool[],
            ssp_data = Matrix{Float64}(undef, 0, 0),
        )
    elseif data_type == "nirs"
        r = _create_recording_nirs(;
            data_type = "nirs",
            _common...,
            wavelengths = Float64[],
            wavelength_index = Int64[],
            optode_pairs = Matrix{Int64}(undef, 0, 0),
            src_labels = String[],
            det_labels = String[],
            opt_labels = String[],
        )
    elseif data_type in ("sensors", "eda", "tpt")
        r = _create_recording_prefiltered(;
            data_type = data_type,
            _common...,
            prefiltering = String[],
        )
    elseif data_type == "mep"
        r = _create_recording_mep(;
            data_type = "mep",
            _common...,
            stimulation_intensity = Int64[],
            coil_type = String[],
            stimulation_sample = Int64[],
            markers_pos = Int64[],
            markers_neg = Int64[],
        )
    end

    hdr = _create_header(; subject = s, recording = r)
    locs = _initialize_locs()

    return NA.NEURO(hdr, String[], markers, locs, time_pts, ep_time, data)
end

"""
    create_time(obj; <keyword arguments>)

Return a copy of `obj` with time vectors built from a specified sampling rate.

`obj` must already contain data.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `fs::Int64`: sampling rate in Hz; must be > 0

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`create_object()`, `create_data()`, `append_channel()`
"""
function create_time(obj::NA.NEURO; fs::Int64)::NA.NEURO
    obj_new = deepcopy(obj)
    create_time!(obj_new; fs = fs)

    return obj_new
end

"""
    create_time!(obj; <keyword arguments>)

Build time vectors from a specified sampling rate in-place.

`obj` must already contain data.

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `fs::Int64`: sampling rate in Hz; must be > 0

# Returns

- `Nothing`

# See also

`create_object()`, `create_data()`, `append_channel()`
"""
function create_time!(obj::NA.NEURO; fs::Int64)::Nothing
    # validate
    length(obj.data) > 0 || throw(ArgumentError("OBJ does not contain data."))
    fs > 0 || throw(ArgumentError("fs must be > 0."))

    obj.header.recording[:sampling_rate] = fs
    obj.time_pts, obj.epoch_time = _get_t(obj)
    _history!(obj, "create_time", (; fs))

    return nothing
end

"""
    create_data(obj; <keyword arguments>)

Return a copy of `obj` with data, channel metadata and time vectors populated.

Auto-generates channel labels of the form `"ch-1"`, `"ch-2"`, … and sets channel type and units uniformly for all new channels.

`obj` must be empty (no data, no time points).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object
- `data::Array{Float64, 3}`: signal data, shape (ch_n, epoch_len, n_epochs)
- `fs::Int64`: sampling rate in Hz; must be > 0
- `type::String`: channel type applied to all channels (must be a recognized type)

# Returns

- `NeuroAnalyzer.NEURO`: output NEURO object

# See also

`create_object()`, `create_time()`, `append_channel()`

# Examples

```julia
obj = create_object(; data_type = "eeg")
# 2 channels, 10 s at 256 Hz, 1 epoch
obj = create_data(obj; data = randn(2, 2560, 1), fs = 256, type = "eeg")
```
"""
function create_data(
    obj::NA.NEURO;
    data::Array{Float64, 3},
    fs::Int64,
    type::String,
)::NA.NEURO
    obj_new = deepcopy(obj)
    create_data!(obj_new; data = data, fs = fs, type = type)

    return obj_new
end

"""
    create_data!(obj; <keyword arguments>)

Populate `obj` with data, channel metadata and time vectors in-place.

Auto-generates channel labels of the form `"ch-1"`, `"ch-2"`, … and sets channel type and units uniformly for all new channels.

`obj` must be empty (no data, no time points).

# Arguments

- `obj::NeuroAnalyzer.NEURO`: input NEURO object; modified in-place
- `data::Array{Float64, 3}`: signal data, shape (ch_n, epoch_len, n_epochs)
- `fs::Int64`: sampling rate in Hz; must be > 0
- `type::String`: channel type applied to all channels (must be a recognized type)

# Returns

- `Nothing`

# See also

`create_object()`, `create_time()`, `append_channel()`

# Examples

```julia
obj = create_object(; data_type = "eeg")
# 2 channels, 10 s at 256 Hz, 1 epoch
create_data!(obj; data = randn(2, 2560, 1), fs = 256, type = "eeg")
```
"""
function create_data!(
    obj::NA.NEURO;
    data::Array{Float64, 3},
    fs::Int64,
    type::String,
)::Nothing
    # validate
    length(obj.data) == 0 || throw(ArgumentError("OBJ already contains data."))
    length(obj.time_pts) == 0 || throw(ArgumentError("OBJ already has time points."))
    _check_var(type, _CHANNEL_TYPES, "type")
    fs > 0 || throw(ArgumentError("fs must be > 0."))

    # number of channels
    ch_n = size(data, 1)

    # channel labels
    clabels = ["ch-$i" for i = 1:ch_n]

    # create new dataset
    obj.data                             = data
    obj.header.recording[:label]         = clabels
    obj.header.recording[:channel_type]  = fill(type, ch_n)
    obj.header.recording[:unit]          = fill(_ch_units(type), ch_n)
    obj.header.recording[:channel_order] = collect(1:ch_n)
    obj.header.recording[:bad_channel]   = zeros(Bool, ch_n)
    obj.header.recording[:sampling_rate] = fs
    # low-pass and high-pass frequency of each channel: no filter
    obj.header.recording[:lowpass]  = fill(fs / 2, ch_n)
    obj.header.recording[:highpass] = zeros(ch_n)
    obj.header.recording[:notch]    = [Float64[] for _ = 1:ch_n]

    # per-channel fields specific to the data type
    rec = obj.header.recording
    dt = rec[:data_type]
    if dt == "avg"
        for (k, v) in _rec_scalar_defaults(type)
            haskey(rec, k) || (rec[k] = deepcopy(v))
        end
        for f in _rec_fields_for_type(type)
            _rec_ensure_ch_field!(rec, f, ch_n)
        end
        type == "mag" && (rec[:magnetometers] = collect(1:ch_n))
        type == "grad" && (rec[:gradiometers] = collect(1:ch_n))
    elseif dt in _EEG_LIKE_DATA
        rec[:transducers] = fill("", ch_n)
        rec[:gain] = ones(ch_n)
        rec[:impedance] = fill(NaN, ch_n)
    elseif dt in _MEG_LIKE_DATA
        rec[:coil_type] = fill("", ch_n)
        rec[:ssp_channels] = zeros(Bool, ch_n)
        type == "mag" && (rec[:magnetometers] = collect(1:ch_n))
        type == "grad" && (rec[:gradiometers] = collect(1:ch_n))
    elseif dt == "mep"
        rec[:stimulation_intensity] = zeros(Int64, ch_n)
        rec[:coil_type] = fill("", ch_n)
    end

    obj.time_pts, obj.epoch_time = _get_t(obj)
    obj.epochs = _epochs_default(nepochs(obj), epoch_duration(obj))
    _history!(obj, "create_data", (; fs, type, data))

    return nothing
end
