export import_thymatron

"""
    import_thymatron(file_name)

Import scanned images of EEG printed by Thymatron ECT equipment and return `NeuroAnalyzer.NEURO` object.

Usually there are three images: baseline, during seizure activity and after seizure activity. If more then one image is provided, images are added as consecutive channels in the same object.

Image properties:

  - 100 DPI
  - 490 x 100 px
  - height 2.5 cm
  - width 12.5 cm

# Arguments

- `file_name::Union{String, Vector{String}}`: name(s) of the file(s) to load; all images must have the same width
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# References

1. Wysokiński A. EEG_ADC: Digitizer and Analyzer of Electroconvulsive Therapy Paper Electroencephalogram Recordings. JECT 2022; 4: 255-256
"""
function import_thymatron(file_name::Union{String, Vector{String}}; line_frequency::Real = 50)::NeuroAnalyzer.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    data_tmp = Vector{Vector{Float64}}()
    sampling_rate = 100 # = DPI

    typeof(file_name) == String && (file_name = [file_name])

    for file_idx in eachindex(file_name)
        isfile(file_name[file_idx]) ||
            throw(ArgumentError("File $(file_name[file_idx]) cannot be loaded."))

        # load data
        img = Gray.(FileIO.load(file_name[file_idx]))

        size(img, 1) > size(img, 2) && (img = rotl90(img))

        size(img, 1) > 100 && (img = img[1:100, :])
        size(img, 2) > 490 && (img = img[:, 1:490])

        dimx = size(img, 1)
        dimy = size(img, 2)

        # adjust histogram
        # in some cases modify the `nbins` parameter for better results
        # alg = Equalization(nbins = 3)
        # img = adjust_histogram(img, alg)

        # denoise image with median filter
        img = mapwindow(median, img, (3, 3))

        # unsharp mask
        # img = unsharp_mask(img, radius=5, amount=2)

        # edge detection: Sobel gradient magnitude (as Images.imedge(img, KernelFactors.sobel)[3])
        grad_y, grad_x = imgradients(img, KernelFactors.sobel)
        img = hypot.(grad_y, grad_x)

        # binarize
        img_bin = binarize(img, Otsu())
        # img_bin = binarize(img, MinimumError())
        img_bin = dilate(img_bin)
        # img_bin = Bool.(img_bin)
        img_bin = Int.(img_bin)
        # fill in discontinuities (empty columns take the trace of the previous column)
        for idx = 2:dimy
            c = img_bin[:, idx]
            sum(c) == 0 && (img_bin[:, idx] = img_bin[:, idx - 1])
        end
        # thinning
        for idx = 1:dimy
            c = img_bin[:, idx]
            l = Int64(div(sum(c), 2))
            l_idx = findfirst(isequal(1), c)
            img_bin[:, idx] .= 0
            l_idx !== nothing && (img_bin[l_idx + l, idx] = 1)
        end

        # interpolate
        t = 1:dimy
        signal = zeros(Int64, dimy)
        for idx = 1:dimy
            signal[idx] = dimx - findfirst(isequal(1), img_bin[:, idx])
        end
        s = round.(Int64, cubic_spline_interpolation(t, signal))
        img_bin = zeros(Int64, size(img_bin))
        for idx = 1:dimy
            img_bin[(dimx - s[idx]), idx] = 1
        end

        # digitize: convert to EEG signal
        px_cm = 0.03937008 * sampling_rate * 10      # 1 dpi = 0.03937008 px/mm => px/mm => px/cm
        px_uv = 200 / px_cm                          # 1 cm = 200 uV => convert to pixels
        px_s = 0.00025 * px_cm                       # 2.5 cm = 1 s => convert to pixels
        eeg_signal = zeros(dimy)
        eeg_time = zeros(dimy)
        for idx = 1:dimy
            eeg_signal[idx] =
                px_uv * ((dimx ÷ 2) - findfirst(isequal(1), img_bin[:, idx]))
            eeg_time[idx] = idx * px_s
        end

        eeg_signal = round.(eeg_signal; digits = 3)

        push!(data_tmp, eeg_signal)
    end

    all(==(length(data_tmp[1])), length.(data_tmp)) ||
        throw(ArgumentError("All images must have the same width."))
    data = zeros(length(data_tmp), length(data_tmp[1]), 1)

    for idx in eachindex(file_name)
        data[idx, :, 1] = data_tmp[idx]
    end

    ch_n = size(data, 1)
    clabels = repeat(["ch"], ch_n)
    for idx = 1:ch_n
        clabels[idx] *= string(idx)
    end
    time_pts = _time_axis(size(data, 2) * size(data, 3), sampling_rate)
    epoch_time = _time_axis(size(data, 2), sampling_rate)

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
        data_type = "eeg",
        file_name = file_name[1],
        file_size_mb = round(sum(filesize.(file_name)) / 1024^2; digits = 2),
        file_type = "Thymatron",
        recording = "",
        recording_date = "",
        recording_time = "",
        channel_type = repeat(["eeg"], ch_n),
        channel_order = _sort_channels(repeat(["eeg"], ch_n)),
        reference = "physical",
        clabels = clabels,
        units = repeat(["μV"], ch_n),
        transducers = repeat([""], ch_n),
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = ones(ch_n),
        bad_channels = zeros(Bool, ch_n),
    )

    hdr = _create_header(; subject = s, recording = r)

    history = String[]

    markers = DataFrame(
        :type => String[],
        :start => Float64[],
        :length => Float64[],
        :value => String[],
        :channel => Vector{String}[],
    )

    locs = _initialize_locs()
    obj = NeuroAnalyzer.NEURO(hdr, history, markers, locs, time_pts, epoch_time, data)
    _initialize_locs!(obj)
    _info(
        "Imported: " *
        uppercase(obj.header.recording[:data_type]) *
        " ($(nchannels(obj)) × $(epoch_len(obj)) × $(nepochs(obj)); $(round(obj.time_pts[end], digits = 2)) s)",
    )

    return obj
end
