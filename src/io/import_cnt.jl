export import_cnt

"""
    import_cnt(file_name; <keyword arguments>)

Load a Neuroscan continuous signal (CNT) file and return a `NeuroAnalyzer.NEURO` object.

CNT files store a fixed 900-byte global header, a per-channel header block (75 bytes × number of channels), multiplexed signal data, and an event table. Three event-table variants are supported (TEEG types 1, 2, and 3). Impedances of the electrodes are stored in `obj.header.recording[:impedance]` (kΩ); if all of them are 0 in the file, they are unknown (`NaN`).

The positions of the EEG channels in the file are the 2-D layout of the display of the recording software, not measured positions: they are fitted to the head (azimuthal equidistant projection, the outermost channels are at the equator) and stored in `obj.locs`. For channels with standard names, more accurate locations can be loaded with `load_locs!()`. ANT Neuro (eego) `.cnt` files have a different format, see `import_ant()`.

# Arguments

- `file_name::String`: name of the file to load
- `detect_type::Bool=true`: infer channel type from channel label
- `clean_labels::Bool=true`: normalize channel labels (see `import_recording()`)
- `data_format::Symbol=:auto`: sample width: `:i16` for 16-bit or `:i32` for 32-bit; `:auto`: from the number of samples in the header; if it is not given or does not match the size of the data, 16-bit samples are assumed (a warning is shown)
- `line_frequency::Real=50`: power line frequency in Hz (50 or 60; not stored in the file), saved in the header (`obj.header.recording[:line_frequency]`)

# Returns

- `NeuroAnalyzer.NEURO`

# Notes

Based on `loadcnt.m` by Sean Fitzgibbon and Arnaud Delorme (https://cnl.salk.edu/~arno/cntload/index.html).

# See also

`import_dat()`, `import_recording()`
"""
function import_cnt(
    file_name::String;
    data_format::Symbol = :auto,
    detect_type::Bool = true,
    clean_labels::Bool = true,
    line_frequency::Real = 50,
)::NA.NEURO
    # validate
    line_frequency > 0 || throw(ArgumentError("line_frequency must be > 0."))
    _check_var(data_format, [:auto, :i32, :i16], "data_format")
    isfile(file_name) ||
        throw(ArgumentError("File $file_name cannot be loaded."))
    lowercase(splitext(file_name)[2]) == ".cnt" ||
        throw(ArgumentError("$file_name is not a CNT file."))

    _is_ant(file_name) &&
        throw(ArgumentError("$file_name is an ANT Neuro (eego) file; use import_ant()."))

    # ------------------------------------------------------------------ #
    # parse fixed-length global header (256 bytes)                       #
    # ------------------------------------------------------------------ #
    # all header reads share a single open/close via the `do` block
    imported_object = open(file_name, "r") do fid
        file_type = "CNT"

        # ------------------------------------------------------------ #
        # global 900-byte header                                        #
        # ------------------------------------------------------------ #
        rev = _vint2str(_fread(fid, 12, :c))
        rev != "Version 3.0" && _warn(
            "CNT files with version other than 3.0 may not import correctly; " *
            "please send this file to adam.wysokinski@neuroanalyzer.org",
        )

        nextfile = _fread(fid, 1, :l)
        prevfile = _fread(fid, 1, :ul) # high-order bits of event table offset
        hdr_type = _fread(fid, 1, :c) # renamed: avoids collision with event `evt_type`
        id = _vint2str(_fread(fid, 20, :c))
        oper = _vint2str(_fread(fid, 20, :c))
        doctor = _vint2str(_fread(fid, 20, :c))
        referral = _vint2str(_fread(fid, 20, :c))
        hospital = _vint2str(_fread(fid, 20, :c))
        patient = _vint2str(_fread(fid, 20, :c))
        age = _fread(fid, 1, :i16)
        sex = _fread(fid, 1, :c)
        hand = _fread(fid, 1, :c)
        med = _vint2str(_fread(fid, 20, :c))
        category = _vint2str(_fread(fid, 20, :c))
        state = _vint2str(_fread(fid, 20, :c))
        label = _vint2str(_fread(fid, 20, :c))
        recording_date = _vint2str(_fread(fid, 10, :c))
        recording_time = _vint2str(_fread(fid, 12, :c))
        mean_age = _fread(fid, 1, :f32)
        stdev = _fread(fid, 1, :f32)
        n = _fread(fid, 1, :i16)
        compfile = _fread(fid, 38, :c)
        spectwincomp = _fread(fid, 1, :f32)
        meanaccuracy = _fread(fid, 1, :f32)
        meanlatency = _fread(fid, 1, :f32)
        sortfile = _fread(fid, 46, :c)
        numevents = _fread(fid, 1, :i)
        compoper = _fread(fid, 1, :c)
        avgmode = _fread(fid, 1, :c)
        review = _fread(fid, 1, :c)
        nsweeps = _fread(fid, 1, :ui16)
        compsweeps = _fread(fid, 1, :ui16)
        acceptcnt = _fread(fid, 1, :ui16)
        rejectcnt = _fread(fid, 1, :ui16)
        pnts = _fread(fid, 1, :ui16)
        ch_n = _fread(fid, 1, :ui16)
        avgupdate = _fread(fid, 1, :ui16)
        domain = _fread(fid, 1, :c)
        variance = _fread(fid, 1, :c)
        sampling_rate = _fread(fid, 1, :ui16)
        scale = _fread(fid, 1, :f64)
        veogcorrect = _fread(fid, 1, :c)
        heogcorrect = _fread(fid, 1, :c)
        aux1correct = _fread(fid, 1, :c)
        aux2correct = _fread(fid, 1, :c)
        veogtrig = _fread(fid, 1, :f32)
        heogtrig = _fread(fid, 1, :f32)
        aux1trig = _fread(fid, 1, :f32)
        aux2trig = _fread(fid, 1, :f32)
        heogchnl = _fread(fid, 1, :i16)
        veogchnl = _fread(fid, 1, :i16)
        aux1chnl = _fread(fid, 1, :i16)
        aux2chnl = _fread(fid, 1, :i16)
        veogdir = _fread(fid, 1, :c)
        heogdir = _fread(fid, 1, :c)
        aux1dir = _fread(fid, 1, :c)
        aux2dir = _fread(fid, 1, :c)
        veog_n = _fread(fid, 1, :i16)
        heog_n = _fread(fid, 1, :i16)
        aux1_n = _fread(fid, 1, :i16)
        aux2_n = _fread(fid, 1, :i16)
        veogmaxcnt = _fread(fid, 1, :i16)
        heogmaxcnt = _fread(fid, 1, :i16)
        aux1maxcnt = _fread(fid, 1, :i16)
        aux2maxcnt = _fread(fid, 1, :i16)
        veogmethod = _fread(fid, 1, :c)
        heogmethod = _fread(fid, 1, :c)
        aux1method = _fread(fid, 1, :c)
        aux2method = _fread(fid, 1, :c)
        ampsensitivity = _fread(fid, 1, :f32)
        lowpass = _fread(fid, 1, :c)
        highpass = _fread(fid, 1, :c)
        notch = _fread(fid, 1, :c)
        autoclipadd = _fread(fid, 1, :c)
        baseline = _fread(fid, 1, :c)
        offstart = _fread(fid, 1, :f32)
        offstop = _fread(fid, 1, :f32)
        reject = _fread(fid, 1, :c)
        rejstart = _fread(fid, 1, :f32)
        rejstop = _fread(fid, 1, :f32)
        rejmin = _fread(fid, 1, :f32)
        rejmax = _fread(fid, 1, :f32)
        trigtype = _fread(fid, 1, :c)
        trigval = _fread(fid, 1, :f32)
        trigchnl = _fread(fid, 1, :c)
        trigmask = _fread(fid, 1, :i16)
        trigisi = _fread(fid, 1, :f32)
        trigmin = _fread(fid, 1, :f32)
        trigmax = _fread(fid, 1, :f32)
        trigdir = _fread(fid, 1, :c)
        autoscale = _fread(fid, 1, :c)
        n2 = _fread(fid, 1, :i16)
        dir = _fread(fid, 1, :c)
        dispmin = _fread(fid, 1, :f32)
        dispmax = _fread(fid, 1, :f32)
        xmin = _fread(fid, 1, :f32)
        xmax = _fread(fid, 1, :f32)
        automin = _fread(fid, 1, :f32)
        automax = _fread(fid, 1, :f32)
        zmin = _fread(fid, 1, :f32)
        zmax = _fread(fid, 1, :f32)
        lowcut = _fread(fid, 1, :f32)
        highcut = _fread(fid, 1, :f32)
        common = _fread(fid, 1, :c)
        savemode = _fread(fid, 1, :c)
        manmode = _fread(fid, 1, :c)
        ref = _fread(fid, 10, :c)
        rectify = _fread(fid, 1, :c)
        displayxmin = _fread(fid, 1, :f32)
        displayxmax = _fread(fid, 1, :f32)
        phase = _fread(fid, 1, :c)
        screen = _fread(fid, 16, :c)
        calmode = _fread(fid, 1, :i16)
        calmethod = _fread(fid, 1, :i16)
        calupdate = _fread(fid, 1, :i16)
        calbaseline = _fread(fid, 1, :i16)
        calsweeps = _fread(fid, 1, :i16)
        calattenuator = _fread(fid, 1, :f32)
        calpulsevolt = _fread(fid, 1, :f32)
        calpulsestart = _fread(fid, 1, :f32)
        calpulsestop = _fread(fid, 1, :f32)
        calfreq = _fread(fid, 1, :f32)
        taskfile = _fread(fid, 34, :c)
        seqfile = _fread(fid, 34, :c)
        spectmethod = _fread(fid, 1, :c)
        spectscaling = _fread(fid, 1, :c)
        spectwindow = _fread(fid, 1, :c)
        spectwinlength = _fread(fid, 1, :f32)
        spectorder = _fread(fid, 1, :c)
        notchfilter = _fread(fid, 1, :c)
        headgain = _fread(fid, 1, :i16)
        additionalfiles = _fread(fid, 1, :i)
        unused = _fread(fid, 5, :c)
        fspstopmethod = _fread(fid, 1, :i16)
        fspstopmode = _fread(fid, 1, :i16)
        fspfvalue = _fread(fid, 1, :f32)
        fsppoint = _fread(fid, 1, :i16)
        fspblocksize = _fread(fid, 1, :i16)
        fspp1 = _fread(fid, 1, :ui16)
        fspp2 = _fread(fid, 1, :ui16)
        fspalpha = _fread(fid, 1, :f32)
        fspnoise = _fread(fid, 1, :f32)
        fspv1 = _fread(fid, 1, :i16)
        montage = _fread(fid, 40, :c)
        eventfile = _fread(fid, 40, :c)
        fratio = _fread(fid, 1, :f32)
        minor_rev = _fread(fid, 1, :c)
        eegupdate = _fread(fid, 1, :i16)
        compressed = _fread(fid, 1, :c)
        xscale = _fread(fid, 1, :f32)
        yscale = _fread(fid, 1, :f32)
        xsize = _fread(fid, 1, :f32)
        ysize = _fread(fid, 1, :f32)
        acmode = _fread(fid, 1, :c)
        commonchnl = _fread(fid, 1, :c)
        xtics = _fread(fid, 1, :c)
        xrange = _fread(fid, 1, :c)
        ytics = _fread(fid, 1, :c)
        yrange = _fread(fid, 1, :c)
        xscalevalue = _fread(fid, 1, :f32)
        xscaleinterval = _fread(fid, 1, :f32)
        yscalevalue = _fread(fid, 1, :f32)
        yscaleinterval = _fread(fid, 1, :f32)
        scaletoolx1 = _fread(fid, 1, :f32)
        scaletooly1 = _fread(fid, 1, :f32)
        scaletoolx2 = _fread(fid, 1, :f32)
        scaletooly2 = _fread(fid, 1, :f32)
        port = _fread(fid, 1, :i16)
        numsamples = _fread(fid, 1, :ui32)
        filterflag = _fread(fid, 1, :c)
        lowcutoff = _fread(fid, 1, :f32)
        lowpoles = _fread(fid, 1, :i16)
        highcutoff = _fread(fid, 1, :f32)
        highpoles = _fread(fid, 1, :i16)
        filtertype = _fread(fid, 1, :c)
        filterdomain = _fread(fid, 1, :c)
        snrflag = _fread(fid, 1, :c)
        coherenceflag = _fread(fid, 1, :c)
        continuoustype = _fread(fid, 1, :c)
        eventtablepos = _fread(fid, 1, :ui32) # low-order bits of event table offset
        continuousseconds = _fread(fid, 1, :f32)
        channeloffset = _fread(fid, 1, :i32)
        autocorrectflag = _fread(fid, 1, :c)
        dcthreshold = _fread(fid, 1, :ui8)

        # ------------------------------------------------------------ #
        # per-channel header (75 bytes × ch_n)                         #
        # ------------------------------------------------------------ #
        clabels = String[]
        creference = Int64[]
        cskip = Int64[]
        creject = Int64[]
        cdisplay = Int64[]
        cbad = Int64[]
        cn = Int64[]
        cavg_reference = Int64[]
        cclipadd = Int64[]
        cx_coord = Float64[]
        cy_coord = Float64[]
        cveog_wt = Float64[]
        cveog_std = Float64[]
        csnr = Float64[]
        cheog_wt = Float64[]
        cheog_std = Float64[]
        cbaseline = Int64[]
        cfiltered = Int64[]
        cfsp = Int64[]
        caux1_wt = Float64[]
        caux1_std = Float64[]
        csenstivity = Float64[]
        cgain = Int64[]
        chipass = Int64[]
        clopass = Int64[]
        cpage = Int64[]
        csize = Int64[]
        cimpedance = Int64[]
        cphysicalchnl = Int64[]
        crectify = Int64[]
        ccalib = Float64[]

        for _ = 1:ch_n
            push!(clabels, _vint2str(_fread(fid, 10, :c)))
            push!(creference, _fread(fid, 1, :c))
            push!(cskip, _fread(fid, 1, :c))
            push!(creject, _fread(fid, 1, :c))
            push!(cdisplay, _fread(fid, 1, :c))
            push!(cbad, _fread(fid, 1, :c))
            push!(cn, _fread(fid, 1, :ui16))
            push!(cavg_reference, _fread(fid, 1, :c))
            push!(cclipadd, _fread(fid, 1, :c))
            push!(cx_coord, _fread(fid, 1, :f32))
            push!(cy_coord, _fread(fid, 1, :f32))
            push!(cveog_wt, _fread(fid, 1, :f32))
            push!(cveog_std, _fread(fid, 1, :f32))
            push!(csnr, _fread(fid, 1, :f32))
            push!(cheog_wt, _fread(fid, 1, :f32))
            push!(cheog_std, _fread(fid, 1, :f32))
            push!(cbaseline, _fread(fid, 1, :i16))
            push!(cfiltered, _fread(fid, 1, :c))
            push!(cfsp, _fread(fid, 1, :c))
            push!(caux1_wt, _fread(fid, 1, :f32))
            push!(caux1_std, _fread(fid, 1, :f32))
            push!(csenstivity, _fread(fid, 1, :f32))
            push!(cgain, _fread(fid, 1, :c))
            push!(chipass, _fread(fid, 1, :c))
            push!(clopass, _fread(fid, 1, :c))
            push!(cpage, _fread(fid, 1, :ui8))
            push!(csize, _fread(fid, 1, :ui8))
            push!(cimpedance, _fread(fid, 1, :ui8))
            push!(cphysicalchnl, _fread(fid, 1, :ui8))
            push!(crectify, _fread(fid, 1, :c))
            push!(ccalib, _fread(fid, 1, :f32))
        end

        # ------------------------------------------------------------ #
        # signal data                                                  #
        # ------------------------------------------------------------ #
        begdata = position(fid)
        # event table offset = (prevfile << 32) | eventtablepos; signal data ends there
        et_offset = (Int64(prevfile) * Int64(2)^32) + Int64(eventtablepos)
        enddata = et_offset

        if data_format === :auto
            # bytes per sample from the number of samples in the header
            per = numsamples > 0 ? (enddata - begdata) ÷ (Int64(numsamples) * ch_n) : 0
            data_format = per == 4 ? :i32 : :i16
            per in (2, 4) || _warn(
                "The sample width cannot be determined from the header: 16-bit samples are assumed (use data_format = :i32 for 32-bit samples).",
            )
        end
        bytes_per_samp = data_format === :i32 ? 4 : 2
        nums = floor(Int64, (enddata - begdata) / ch_n / bytes_per_samp)

        seek(fid, begdata)
        # CNT stores samples in multiplexed order: ch1_s1, ch2_s1, ..., chN_s1, ch1_s2, ...
        # read into a flat buffer - avoids millions of individual _fread calls
        raw =
            read!(fid, Matrix{data_format === :i32 ? Int32 : Int16}(undef, ch_n, nums))

        # scale to μV: value_μV = (raw - baseline) × sensitivity × (calibration / 204.8)
        data = zeros(ch_n, nums, 1)
        _scale_samples!(
            data, raw, ltoh, csenstivity .* (ccalib ./ 204.8);
            offset = Float64.(cbaseline),
        )

        # ------------------------------------------------------------ #
        # event table                                                  #
        # ------------------------------------------------------------ #
        seek(fid, et_offset)

        teeg = _fread(fid, 1, :ui8)
        et_fsize = _fread(fid, 1, :ui32)
        _et_reserved = _fread(fid, 1, :ui32)

        sizeEvent1 = 8
        sizeEvent2 = 19
        sizeEvent3 = 19
        evt_stimtype = Int64[]
        evt_offset = Int64[]
        evt_type = Int64[]
        evt_code = Int64[]
        nevents = 0

        if teeg == 2
            nevents = Int(et_fsize ÷ sizeEvent2)
            for _ = 1:nevents
                push!(evt_stimtype, _fread(fid, 1, :ui16))
                _fread(fid, 1, :c)
                _fread(fid, 1, :ui8)
                push!(evt_offset, _fread(fid, 1, :i32))
                push!(evt_type, _fread(fid, 1, :i16))
                push!(evt_code, _fread(fid, 1, :i16))
                _fread(fid, 1, :f32)
                _fread(fid, 1, :c)
                _fread(fid, 1, :c)
                _fread(fid, 1, :c)
            end

        elseif teeg == 3
            # type 3: offset field encodes the global sample frame directly
            nevents = Int(et_fsize ÷ sizeEvent3)
            for _ = 1:nevents
                push!(evt_stimtype, _fread(fid, 1, :ui16))
                _fread(fid, 1, :c)
                _fread(fid, 1, :ui8)
                os = _fread(fid, 1, :ui32)
                push!(evt_offset, os * bytes_per_samp * ch_n)
                push!(evt_type, _fread(fid, 1, :i16))
                push!(evt_code, _fread(fid, 1, :i16))
                _fread(fid, 1, :f32)
                _fread(fid, 1, :c)
                _fread(fid, 1, :c)
                _fread(fid, 1, :c)
            end

        elseif teeg == 1
            nevents = Int(et_fsize ÷ sizeEvent1)
            for _ = 1:nevents
                push!(evt_stimtype, _fread(fid, 1, :ui16))
                _fread(fid, 1, :c)
                _fread(fid, 1, :ui8)
                push!(evt_offset, _fread(fid, 1, :i32))
                # event1 has no type/code fields; vectors stay empty
            end
        else
            _warn("Unknown event table type (TEEG=$teeg); events will not be imported.")
        end

        # convert byte offsets → sample indices
        # initial_offset = 900-byte global header + 75-byte-per-channel header
        if nevents > 0
            initial_offset = 900 + (ch_n * 75)
            @inbounds for idx = 1:nevents
                evt_offset[idx] = if teeg == 3
                    evt_offset[idx] ÷ (bytes_per_samp * ch_n)
                else
                    (evt_offset[idx] - initial_offset) ÷ (bytes_per_samp * ch_n)
                end
            end
        end

        return (;
            patient, recording_date, recording_time, ch_n, sampling_rate,
            clabels, cbaseline, csenstivity, ccalib, cx_coord, cy_coord,
            begdata, eventtablepos, prevfile, data_format, data,
            nevents, evt_stimtype, evt_offset, evt_type, evt_code, cimpedance,
        )
    end
    # file closed here in all cases, including exceptions

    # unpack named tuple
    (;
        patient, recording_date, recording_time, ch_n, sampling_rate,
        clabels, cbaseline, csenstivity, ccalib, cx_coord, cy_coord,
        begdata, eventtablepos, prevfile, data_format, data,
        nevents, evt_stimtype, evt_offset, evt_type, evt_code, cimpedance,
    ) = imported_object
    # reuse binding

    # ------------------------------------------------------------------ #
    # channel types and units                                            #
    # ------------------------------------------------------------------ #
    # (the reference may be a part of the labels, which is removed from the clean labels)
    raw_labels = clabels
    clean_labels && (clabels = _clean_labels(clabels))
    ch_type = detect_type ? _set_channel_types(clabels, "eeg") : repeat(["eeg"], ch_n)
    # samples are scaled to μV above: e.g. an ECG channel stays in μV (its default unit would be mV)
    units, _ = _resolve_units(fill("μV", ch_n), ch_type)

    # ------------------------------------------------------------------ #
    # build markers DataFrame from parsed event table                    #
    # ------------------------------------------------------------------ #
    markers = if nevents == 0
        DataFrame(
            :type => String[],
            :start => Float64[],
            :length => Float64[],
            :value => String[],
            :channel => Vector{String}[],
        )
    else
        # value: the trigger code (StimType), as in MNE-Python, EEGLAB and FieldTrip
        # start: the sample of the event's byte offset (MNE-Python places events 1 sample earlier)
        DataFrame(
            :type => fill("stim", nevents),
            :start => evt_offset ./ sampling_rate,
            :length => fill(0.0, nevents),
            :value => string.(evt_stimtype),
            :channel => [String[] for _ = 1:nevents],
        )
    end

    # ------------------------------------------------------------------ #
    # time axes                                                          #
    # ------------------------------------------------------------------ #
    nums = size(data, 2)
    # FIX: original had identical expressions for time_pts and epoch_time;
    # they are only equal because the data has a single epoch. Unified.
    time_pts = _time_axis(nums, sampling_rate)
    epoch_time = time_pts   # single epoch → identical

    # ------------------------------------------------------------------ #
    # assemble NEURO object                                              #
    # ------------------------------------------------------------------ #
    s = _create_subject(;
        id = "", first_name = "", middle_name = "",
        last_name = patient,
        head_circumference = -1,
        nasion_inion = -1,
        tragus_tragus = -1,
        handedness = "",
        weight = -1,
        height = -1,
    )
    r = _create_recording_eeg(;
        data_type = "eeg",
        file_name = file_name,
        file_type = "CNT",
        recording = "",
        recording_date = recording_date,
        recording_time = _time_separator(recording_time),
        channel_type = ch_type,
        channel_order = _sort_channels(ch_type),
        reference = _detect_montage(raw_labels, ch_type, "eeg"),
        clabels = clabels,
        transducers = repeat([""], ch_n),
        units = units,
        prefiltering = repeat([""], ch_n),
        line_frequency = line_frequency,
        sampling_rate = sampling_rate,
        gain = ones(ch_n),
        # kΩ; all zeros: not measured
        impedance = all(iszero, cimpedance) ? fill(NaN, ch_n) : Float64.(cimpedance),
        bad_channels = zeros(Bool, ch_n),
    )
    hdr = _create_header(; subject = s, recording = r)

    locs = _cnt_locs(clabels, ch_type, cx_coord, cy_coord)
    obj = NA.NEURO(hdr, String[], markers, locs, time_pts, epoch_time, data)
    if DataFrames.nrow(locs) > 0
        _info("The channel locations are the 2-D display layout of the recording software")
    else
        _initialize_locs!(obj)
    end

    _imported(obj)

    return obj
end

# channel locations from the display layout of a CNT file (x: right, y: down; arbitrary
# units), EEG channels only: scaled to the unit circle in each direction, then projected to
# the unit sphere (azimuthal equidistant projection: 1 is the equator)
function _cnt_locs(
    clabels::Vector{String},
    ch_type::Vector{String},
    x::Vector{Float64},
    y::Vector{Float64},
)::DataFrame
    k = findall(i -> ch_type[i] == "eeg" && isfinite(x[i]) && isfinite(y[i]), eachindex(x))
    # (at least a few channels are needed to find the center and the size of the layout)
    length(k) < 5 && return _initialize_locs()
    (x1, x2), (y1, y2) = extrema(x[k]), extrema(y[k])
    (x2 > x1 && y2 > y1) || return _initialize_locs()
    xyz = zeros(length(x), 3)
    for i in k
        u = 2 * (x[i] - x1) / (x2 - x1) - 1
        v = 1 - 2 * (y[i] - y1) / (y2 - y1)
        r = hypot(u, v)
        a = min(r, 1) * 90
        xyz[i, :] = r == 0 ? [0, 0, 1] : [u / r * sind(a), v / r * sind(a), cosd(a)]
    end
    return _xyz_locs(clabels, xyz)
end
