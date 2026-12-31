export import_duomag

"""
    import_duomag(file_name)

Load a DuoMAG TMS MEP recording file (`.ascii` or `.m`) and return a `NeuroAnalyzer.NEURO` object.

Each pulse is one epoch (time 0: the pulse), each recorded muscle one channel (`"MEP"`, or `"MEP1"`, `"MEP2"`, … for several channels). The signals are baseline-corrected, the stimulation artifacts are suppressed, and the amplitudes are scaled to μV on import.

The stimulation parameters are stored in the epoch metadata (`obj.epochs`): `stimulation_intensity` (% of the maximum stimulator output) and `coil_type`; the condition of the epoch is the intensity, e.g. `"65%"`, so that `average_epochs(obj; condition = "65%")` averages the pulses of one intensity. The time of the pulses in the recording is not stored in the file (`onset`: `NaN`).

The pulses are markers of the type `"stim"` (value `"TMS"`), the peaks detected by the stimulator markers of the type `"peak"` (values `"positive"` and `"negative"`).

# Arguments

- `file_name::String`: path to the `.ascii` or `.m` file

# Returns

- `NeuroAnalyzer.NEURO`

# See also

`average_epochs()`, `avg_measures()`, `plot_avg()`

# Examples

```julia
mep = import_duomag("mep.ascii")
# peak-to-peak amplitude of each pulse
avg_measures(mep; t = (0.015, 0.05)).ptp
# average of all pulses
avg = average_epochs(mep)
plot_avg(avg; ch = "MEP", epochs = true)
```
"""
function import_duomag(file_name::String)::NA.NEURO
    # validate
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    detect_format(file_name) === :duomag ||
        throw(ArgumentError("$file_name is not DuoMAG file."))

    # extract extension once - used in every branch below.
    ext = lowercase(splitext(file_name)[2])

    # ------------------------------------------------------------------ #
    # parse format-specific header and signal data                       #
    # both branches use open(...) do to guarantee close on exception     #
    # ------------------------------------------------------------------ #

    if ext == ".ascii"
        sw_version, subject, subject_id, record_id, record_created,
        sampling_interval, sampling_interval_unit,
        sensitivity, sensitivity_unit,
        signal_count, samples_count,
        stim_id, ch_id,
        stim_sample, stim_intens, coil_type,
        markers_pos, markers_neg,
        mep_signal = open(file_name, "r") do f
            readline(f) # [Header]
            readline(f) # sw_name (unused)
            sw_version = split(strip(readline(f)), '=')[2]
            subject = split(strip(readline(f)), '=')[2]
            subject_id = split(strip(readline(f)), '=')[2]
            record_id = split(strip(readline(f)), '=')[2]
            record_created = split(strip(readline(f)), '=')[2]
            readline(f) # method (unused)
            readline(f) # [MarkerLegend]
            readline(f) # marker latency unit (unused)
            readline(f) # [SignalLegend]
            sampling_interval = parse(Int, split(strip(readline(f)), '=')[2])
            sampling_interval_unit =
                replace(split(strip(readline(f)), '=')[2], "\xb5" => "μ")
            sensitivity = parse(
                Float64,
                replace(split(strip(readline(f)), '=')[2], ',' => '.'),
            )
            sensitivity_unit = replace(split(strip(readline(f)), '=')[2], "\xb5" => "μ")
            signal_count = parse(Int, split(strip(readline(f)), '=')[2])
            # number of the stimulation and of the channel of each signal
            stim_id = parse.(Int, split(strip(readline(f)), ' ')[2:end])
            ch_id = parse.(Int, split(strip(readline(f)), ' ')[2:end])
            samples_count = parse.(Int, split(strip(readline(f)), ' ')[2:end])
            stim_sample = parse.(Int, split(strip(readline(f)), ' ')[2:end])
            stim_intens = parse.(Int, split(strip(readline(f)), ' ')[2:end])
            coil_type = split(strip(readline(f)), ' ')[2:end]
            readline(f) # [MarkerData]

            # times of the peaks after the pulse (ms, NaN: "N/A"): the negative peaks (A-),
            # then the positive ones (A+); the polarity is inverted below
            parse_marker_line(l) = begin
                raw = replace.(split(strip(l), ' ')[2:end], ',' => '.')
                parse.(Float64, replace.(raw, "N/A" => "NaN")) ./ 1000
            end
            markers_pos = parse_marker_line(readline(f))
            markers_neg = parse_marker_line(readline(f))
            readline(f) # [SignalData]

            # signal matrix: rows = samples, columns = signals
            mep_signal = zeros(samples_count[1], signal_count)
            for idx in axes(mep_signal, 1)
                mep_signal[idx, :] = parse.(
                    Float64,
                    replace.(split(strip(readline(f)), ' '), ',' => '.'),
                )
            end

            return sw_version, subject, subject_id, record_id, record_created,
            sampling_interval, sampling_interval_unit,
            sensitivity, sensitivity_unit,
            signal_count, samples_count,
            stim_id, ch_id,
            stim_sample, stim_intens, coil_type,
            markers_pos, markers_neg, mep_signal
        end
        # file closed here

    elseif ext == ".m"
        sw_version, subject, subject_id, record_id, record_created,
        sampling_interval, sampling_interval_unit,
        sensitivity, sensitivity_unit,
        signal_count, samples_count,
        stim_id, ch_id,
        stim_sample, stim_intens, coil_type,
        markers_pos, markers_neg,
        mep_signal = open(file_name, "r") do f
            readline(f)
            record_info = readline(f)
            readline(f)
            signals_info = readline(f)
            readline(f)
            stimulations_info = readline(f)
            readline(f)
            signals_data = readline(f)
            readline(f)
            markers_raw = readline(f)

            # -------------------------------------------------------- #
            # helper: strip MATLAB struct wrapper and split on comma   #
            # -------------------------------------------------------- #
            parse_struct(s, prefix) = begin
                s = replace(
                    s, prefix => "", ");" => "", "\xb5" => "μ",
                    "'" => "", "{" => "", "}" => "", ";" => " ",
                )
                split(s, ',')
            end

            ri = parse_struct(record_info, "RecordInfo = struct(")
            record_id = ri[2]
            subject = ri[4]
            subject_id = ri[6]
            record_created = ri[8]
            sw_version = ri[10]
            signal_count = parse(Int64, ri[16])
            samples_count = [parse(Int64, ri[18])]
            sampling_interval = parse(Int64, ri[20])
            sampling_interval_unit = ri[22]

            # number of the stimulation and of the channel of each signal ("St1Ch1")
            id = collect(eachmatch(r"'St(\d+)Ch(\d+)'", signals_info))
            stim_id = [parse(Int64, x[1]) for x in id]
            ch_id = [parse(Int64, x[2]) for x in id]

            si = parse_struct(signals_info, "SignalsInfo = struct(")
            popfirst!(si)
            popfirst!(si)
            sensitivity = parse(Float64, split(si[2], ' ')[1])
            sensitivity_unit = split(si[2], ' ')[2]

            sti = parse_struct(stimulations_info, "StimulationInfo = struct(")
            popfirst!(sti)
            popfirst!(sti)
            stim_intens = Int64[]
            coil_type = String[]
            for idx = 2:2:(2 * signal_count)
                push!(stim_intens, parse(Int64, split(sti[idx], ' ')[1]))
                push!(coil_type, split(sti[idx], ' ')[2])
            end

            sd = replace(signals_data, "SignalsData = [" => "", "];" => "")
            sd_rows = split(sd, ';')
            mep_signal = zeros(length(sd_rows), length(split(sd_rows[1], ' ')))
            for idx in eachindex(sd_rows)
                mep_signal[idx, :] = parse.(Float64, split(sd_rows[idx], ' '))
            end

            mk = parse_struct(markers_raw, "Markers = struct(")
            popfirst!(mk)
            popfirst!(mk)

            stim_sample = zeros(Int64, signal_count)
            # samples of the peaks (NaN: no peak): positive and negative after the inversion
            # of the polarity below
            markers_pos = fill(NaN, signal_count) # A-
            markers_neg = fill(NaN, signal_count) # A+

            for idx = 2:2:length(mk)
                tmp = split(mk[idx], ' ')
                length(tmp) < 3 && continue
                stim_number = parse(Int64, tmp[3])
                tmp[1] == "Stim" && (stim_sample[stim_number] = parse(Int64, tmp[2]))
                tmp[1] == "A-" && (markers_pos[stim_number] = parse(Int64, tmp[2]))
                tmp[1] == "A+" && (markers_neg[stim_number] = parse(Int64, tmp[2]))
            end
            # samples → times after the pulse (s)
            dt = sampling_interval * (sampling_interval_unit == "ms" ? 1.0e-3 : 1.0e-6)
            markers_pos = (markers_pos .- stim_sample) .* dt
            markers_neg = (markers_neg .- stim_sample) .* dt

            return sw_version, subject, subject_id, record_id, record_created,
            sampling_interval, sampling_interval_unit,
            sensitivity, sensitivity_unit,
            signal_count, samples_count,
            stim_id, ch_id,
            stim_sample, stim_intens, coil_type,
            markers_pos, markers_neg, mep_signal
        end
        # file closed here

    end

    # ------------------------------------------------------------------ #
    # signal processing: transpose, invert polarity, suppress artifact,  #
    # remove DC, apply sensitivity gain                                  #
    # ------------------------------------------------------------------ #
    data = zeros(size(mep_signal, 2), size(mep_signal, 1), 1)
    for idx in axes(data, 1)
        data[idx, :, 1] = @views -mep_signal[:, idx]
        # suppress stimulation artefact (±10 samples around stim sample, within the signal)
        a1 = clamp(stim_sample[idx] - 10, 1, size(data, 2))
        a2 = clamp(stim_sample[idx] + 10, 1, size(data, 2))
        data[idx, a1:a2, 1] .*= 0.05
        # remove DC offset relative to pre-stim baseline
        data[idx, :] = _remove_dc(data[idx, :], max(stim_sample[idx] - 10, 1))
    end
    data .*= sensitivity

    # ------------------------------------------------------------------ #
    # unit conversion to μV                                              #
    # ------------------------------------------------------------------ #
    sensitivity_unit == "mV" && (data .*= 1.0e3)
    sensitivity_unit == "V" && (data .*= 1.0e6)

    # sampling interval to sampling rate
    sampling_interval_unit == "μs" && (sampling_interval *= 1.0e-6)
    sampling_interval_unit == "ms" && (sampling_interval *= 1.0e-3)
    sampling_rate = round(Int64, 1 / sampling_interval)

    # ------------------------------------------------------------------ #
    # signals → channels × epochs (pulses)                               #
    # ------------------------------------------------------------------ #
    chs, stims = sort(unique(ch_id)), sort(unique(stim_id))
    ch_n, ep_n = length(chs), length(stims)
    # signal of each channel and pulse
    sig = [findall((ch_id .== c) .& (stim_id .== st)) for c in chs, st in stims]
    (length(stim_id) == length(ch_id) == signal_count && all(x -> length(x) == 1, sig)) ||
        throw(
            ArgumentError(
                "DuoMAG files with a different number of signals per pulse are not supported; please send this file to adam.wysokinski@neuroanalyzer.org",
            ),
        )
    sig = only.(sig)

    # the pulse is at the same sample of all epochs: signals are cut to the common range
    n_pre = minimum(stim_sample)
    n_post = minimum(size(data, 2) .- stim_sample)
    signals = data
    data = zeros(ch_n, n_pre + n_post, ep_n)
    for ep_idx = 1:ep_n, ch_idx = 1:ch_n
        k = sig[ch_idx, ep_idx]
        data[ch_idx, :, ep_idx] =
            @view signals[k, (stim_sample[k] - n_pre + 1):(stim_sample[k] + n_post), 1]
    end

    clabels = ch_n == 1 ? ["MEP"] : ["MEP$c" for c in chs]

    # time axis: the pulse is at 0 s
    time_pts = _time_axis(size(data, 2) * ep_n, sampling_rate)
    epoch_time = _time_axis(size(data, 2), sampling_rate; t0 = -n_pre / sampling_rate)

    epochs = _mep_epochs(
        stim_intens[sig[1, :]],
        # (no coil: "----")
        [all(==('-'), c) ? "" : string(c) for c in coil_type[sig[1, :]]],
        basename(file_name),
    )
    markers = _mep_markers(
        markers_pos[sig], markers_neg[sig], clabels;
        t0 = n_pre / sampling_rate, ep_dur = size(data, 2) / sampling_rate,
    )

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                               #
    # ------------------------------------------------------------------ #
    s = _create_subject(;
        id = string(subject_id),
        first_name = "",
        middle_name = "",
        last_name = string(subject),
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        handedness = "",
        weight = -1,
        height = -1,
    )
    r = _create_recording_mep(;
        data_type = "mep",
        file_name = file_name,
        file_type = "DuoMAG",
        recording = "",
        recording_date = string(split(record_created, ' ')[1]),
        recording_time = _time_separator(split(record_created, ' ')[2]),
        channel_type = repeat(["mep"], ch_n),
        channel_order = _sort_channels(repeat(["mep"], ch_n)),
        clabels = clabels,
        units = repeat(["μV"], ch_n),
        prefiltering = String[],
        sampling_rate = sampling_rate,
        bad_channels = zeros(Bool, ch_n),
    )
    hdr = _create_header(; subject = s, recording = r)

    locs = _initialize_locs()
    obj = NA.NEURO(hdr, String[], markers, epochs, locs, time_pts, epoch_time, data)

    _imported(obj)

    return obj
end
