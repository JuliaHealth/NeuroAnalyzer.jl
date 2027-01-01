# sounds of NeuroTester (see test_sound!()): calculation of the samples and playback
#
# The audio stream is open for the whole test and plays silence between the sounds, so that a sound
# never waits for the device. The samples are mixed in a function called by the audio driver in its
# own thread: playback does not depend on the test, which may be waiting for a flip. This function
# must not allocate, wait or throw errors.

# styles of generated sounds
const _TEST_SOUND_STYLES = ("tone", "white", "pink", "click")
# sounds played at the same time
const _TEST_SOUND_SLOTS = 16
# fade out of a stopped sound, s
const _TEST_SOUND_FADE = 0.01
# width of a click, s
const _TEST_CLICK = 0.0001
# lowest frequency of pink noise, Hz
const _TEST_PINK_MIN = 20.0

# highest level of noise, dB: its peaks are 13 dB above its RMS (4.5 SD)
const _TEST_NOISE_MAX = -10.0

# default latency, s
const _TEST_SOUND_LATENCY = 0.02

# --- PortAudio ---

# structures of the library
struct _PaStreamParameters
    device::Cint
    channels::Cint
    format::Culong
    latency::Cdouble
    specific::Ptr{Cvoid}
end
const _PA_FLOAT32 = Culong(1)

struct _PaDeviceInfo
    version::Cint
    name::Ptr{Cchar}
    api::Cint
    max_input_channels::Cint
    max_output_channels::Cint
    low_input_latency::Cdouble
    low_output_latency::Cdouble
    high_input_latency::Cdouble
    high_output_latency::Cdouble
    rate::Cdouble
end

struct _PaStreamInfo
    version::Cint
    input_latency::Cdouble
    output_latency::Cdouble
    rate::Cdouble
end

# error of a function of the library
function _test_pa(code::Cint)::Nothing
    code < 0 || return nothing
    msg = unsafe_string(@ccall libportaudio.Pa_GetErrorText(code::Cint)::Cstring)
    return throw(ArgumentError("Sound cannot be played: $msg."))
end

# start the library when the first sound is created
const _TEST_PA_READY = Ref(false)
function _test_pa_init()::Nothing
    _TEST_PA_READY[] && return nothing
    if Sys.islinux()
        # configuration of ALSA and its plugin for the sound server
        dirs = ("/usr/share/alsa", "/usr/local/share/alsa", "/etc/alsa")
        i = findfirst(d -> isfile(joinpath(d, "alsa.conf")), dirs)
        haskey(ENV, "ALSA_CONFIG_DIR") ||
            isnothing(i) ||
            (ENV["ALSA_CONFIG_DIR"] = dirs[i])
        haskey(ENV, "ALSA_PLUGIN_DIR") ||
            !alsa_plugins_jll.is_available() ||
            (
                ENV["ALSA_PLUGIN_DIR"] =
                    joinpath(alsa_plugins_jll.artifact_dir, "lib", "alsa-lib")
            )
    end
    # ALSA prints messages about all devices that are not available
    code = redirect_stderr(devnull) do
        return @ccall libportaudio.Pa_Initialize()::Cint
    end
    _test_pa(code)
    _TEST_PA_READY[] = true
    atexit(() -> @ccall libportaudio.Pa_Terminate()::Cint)
    return nothing
end

_test_pa_device(i::Integer)::_PaDeviceInfo =
    unsafe_load(@ccall libportaudio.Pa_GetDeviceInfo(i::Cint)::Ptr{_PaDeviceInfo})

# --- samples ---

# fields of a sound, validated; `d`: from the file or from test_sound!(); `dir`: folder of the files
function _test_sound_fields(
    d::Dict{String, Any},
    dir::String,
    where::String,
)::Dict{String, Any}
    s = Dict{String, Any}("type" => "sound")
    s["ear"] = _test_choice(d, "ear", ("both", "left", "right"), where, "both")
    s["volume"] = _test_sound_volume(d, where)
    # nothing: a constant time after the onset of the stimuli
    s["delay"] =
        haskey(d, "delay") ? Float64(_test_nonnegative(d, "delay", where, 0.0)) : nothing
    is_file = haskey(d, "file")
    if haskey(d, "level_spl")
        haskey(d, "level") &&
            _test_error(where, "either \"level\" or \"level_spl\" must be given.")
        _test_isnum(d["level_spl"]) ||
            _test_error(where, "level_spl must be a number, in dB SPL.")
        s["level_spl"] = Float64(d["level_spl"])
        s["level"] = nothing # calculated from the calibration: _test_sound_level()
    else
        s["level"] = get(d, "level", is_file ? 0 : -20)
        _test_isnum(s["level"]) && s["level"] <= 0 || _test_error(
            where,
            "level must be a number ≤ 0, in dB (0: the loudest sound without distortion).",
        )
        s["level"] = Float64(s["level"])
    end

    # fields used by some of the sounds
    allowed(keys, name) =
        for k in _TEST_FIELDS.sound
            k in
            ("type", "ear", "level", "level_spl", "volume", "position", "delay", keys...) ||
                !haskey(d, k) ||
                _test_error(where, "\"$k\" is not used by $name.")
        end
    if is_file
        allowed(("file", "ramp"), "a sound from a file")
        s["file"] = normpath(joinpath(dir, _test_string(d, "file", where)))
        isfile(s["file"]) || _test_error(where, "file $(s["file"]) not found.")
        lowercase(splitext(s["file"])[2]) == ".wav" ||
            _test_error(where, "$(s["file"]) is not a WAV file.")
        s["ramp"] = _test_nonnegative(d, "ramp", where, 0.0)
        return s
    end

    style = s["style"] = _test_choice(d, "style", _TEST_SOUND_STYLES, where, "tone")
    s["duration"] = _test_positive(d, "duration", where)
    if style == "click"
        allowed(("style", "duration", "rate"), "clicks")
        s["rate"] = _test_positive(d, "rate", where)
        isnothing(s["rate"]) == isnothing(s["duration"]) || _test_error(
            where,
            "a train of clicks requires both \"rate\" and \"duration\"; a single click has none of them.",
        )
        isnothing(s["rate"]) ||
            s["rate"] <= 1000 ||
            _test_error(where, "rate must be ≤ 1000 clicks per second.")
        return s
    end
    isnothing(s["duration"]) && _test_error(where, "\"duration\" is missing.")
    s["ramp"] = _test_nonnegative(d, "ramp", where, min(0.01, s["duration"] / 2))
    2 * s["ramp"] <= s["duration"] ||
        _test_error(where, "ramp must be at most half of the duration.")
    common = ("style", "duration", "ramp", "modulation", "depth")
    if style == "tone"
        allowed((common..., "frequency"), "a tone")
        s["frequency"] = _test_positive(d, "frequency", where)
        isnothing(s["frequency"]) && _test_error(where, "\"frequency\" is missing.")
        s["frequency"] <= 20000 || _test_error(where, "frequency must be ≤ 20000 Hz.")
    else
        allowed((common..., "seed"), "noise")
        x = get(d, "seed", 1)
        _test_isnum(x) && isinteger(x) && x >= 0 ||
            _test_error(where, "seed must be a whole number ≥ 0.")
        s["seed"] = Int64(x)
        isnothing(s["level"]) || s["level"] <= _TEST_NOISE_MAX ||
            _test_error(
                where,
                "level of noise must be ≤ $(round(Int64, _TEST_NOISE_MAX)) dB: its peaks would be cut off.",
            )
    end
    s["modulation"] = _test_positive(d, "modulation", where)
    haskey(d, "depth") &&
        isnothing(s["modulation"]) &&
        _test_error(where, "\"depth\" requires \"modulation\".")
    s["depth"] = Float64(_test_nonnegative(d, "depth", where, 1.0))
    s["depth"] <= 1 || _test_error(where, "depth must be 0 to 1.")
    return s
end

# volume of the left and right channel, 0 to 1, from the fields `volume` and `position`
function _test_sound_volume(d::Dict{String, Any}, where::String)::Tuple{Float64, Float64}
    v = get(d, "volume", 1)
    two = v isa AbstractVector
    (two ? length(v) == 2 : true) &&
    all(x -> _test_isnum(x) && 0 <= x <= 1, two ? v : [v]) ||
        _test_error(where, "volume must be a number or [left, right], 0 to 1.")
    l, r = two ? Float64.((v[1], v[2])) : (Float64(v), Float64(v))
    haskey(d, "position") || return (l, r)
    p = d["position"]
    p isa AbstractVector && length(p) == 2 &&
    all(x -> _test_isnum(x) && abs(x) <= 0.5, p) ||
        _test_error(
            where,
            "position of a sound must be [x, y], -0.5 to 0.5 (center of the head: [0, 0]).",
        )
    two && _test_error(where, "\"position\" requires one \"volume\" for both ears.")
    get(d, "ear", "both") == "both" ||
        _test_error(where, "\"position\" requires ear = \"both\".")
    # the same as in avh()
    return (l, r) .* _avh_weights(p[1], p[2])
end

# level of a sound in dB (for a file: change of its level); `level_spl` is converted with the
# calibration: (level of a tone, its measured dB SPL); `wav`: content of the file
function _test_sound_level(
    f::Dict{String, Any},
    calibration::Union{Nothing, Tuple{Float64, Float64}},
    wav::Union{Nothing, Tuple{Matrix{Float64}, Float64}} = nothing,
)::Float64
    haskey(f, "level_spl") || return f["level"]
    isnothing(calibration) && throw(
        ArgumentError(
            "level_spl requires the calibration of the sound output (calibration in settings.toml or sound_calibration of test_window()).",
        ),
    )
    level = f["level_spl"] - calibration[2] + calibration[1]
    limit = get(f, "style", "") in ("white", "pink") ? _TEST_NOISE_MAX : 0.0
    if haskey(f, "file")
        # RMS of the louder channel as that of a tone; at most: no samples are cut off
        y = wav[1]
        m = sqrt(maximum(mean(abs2, y; dims = 1)))
        m > 0 || throw(ArgumentError("$(f["file"]) is silent: level_spl cannot be set."))
        level += 20 * log10(sqrt(1 / 2) / m)
        limit = -20 * log10(maximum(abs, y))
    end
    level <= limit + 1e-9 || throw(
        ArgumentError(
            "level_spl = $(f["level_spl"]) of the sound \"$(_test_sound_label(f))\" is not possible: at most $(round(f["level_spl"] - level + limit; digits = 1)) dB SPL at this volume of the system.",
        ),
    )
    return level
end

# name in the log
_test_sound_label(f::Dict{String, Any})::String =
    get(() -> haskey(f, "file") ? basename(f["file"]) : f["style"], f, "label")

# load a WAV file: samples × channels (1 or 2) and the sampling rate
function _test_sound_load(file::String)::Tuple{Matrix{Float64}, Float64}
    y, fs = try
        wavread(file)
    catch err
        throw(ArgumentError("File $file cannot be loaded: $(sprint(showerror, err))"))
    end
    size(y, 2) in (1, 2) ||
        throw(ArgumentError("$file has $(size(y, 2)) channels; 1 or 2 are supported."))
    size(y, 1) > 0 || throw(ArgumentError("$file has no samples."))
    return Matrix{Float64}(reshape(y, size(y, 1), :)), Float64(fs)
end

# samples of a sound (2 channels × samples) at the sampling rate of the audio stream;
# `wav`: content of the file
function _test_sound_data(
    f::Dict{String, Any},
    rate::Float64,
    wav::Union{Nothing, Tuple{Matrix{Float64}, Float64}} = nothing,
)::Matrix{Float32}
    a = exp10(f["level"] / 20)
    if haskey(f, "file")
        y, fs = isnothing(wav) ? _test_sound_load(f["file"]) : wav
        if fs != rate
            r = round(Int64, rate) // round(Int64, fs)
            y = reduce(hcat, [resample(y[:, c], r) for c in axes(y, 2)])
        end
        size(y, 2) == 1 && (y = [y y])
        y = a .* y
    else
        style = f["style"]
        if style == "click"
            width = max(1, round(Int64, _TEST_CLICK * rate))
            n = isnothing(f["duration"]) ? width : round(Int64, f["duration"] * rate)
            x = zeros(n)
            n_clicks =
                isnothing(f["rate"]) ? 1 : ceil(Int64, f["duration"] * f["rate"] - 1e-9)
            for k = 0:(n_clicks - 1)
                i = k == 0 ? 0 : round(Int64, k / f["rate"] * rate)
                x[(i + 1):min(n, i + width)] .= a
            end
        else
            n = max(1, round(Int64, f["duration"] * rate))
            t = (0:(n - 1)) ./ rate
            if style == "tone"
                f["frequency"] < rate / 2 || throw(
                    ArgumentError(
                        "frequency = $(f["frequency"]) is not possible at the sampling rate of $rate Hz.",
                    ),
                )
                x = sinpi.(2 .* f["frequency"] .* t)
            else
                x = randn(Random.Xoshiro(f["seed"]), n)
                if style == "pink"
                    # power proportional to 1 / f
                    s = rfft(x)
                    frq = (0:(length(s) - 1)) .* (rate / n)
                    s .*= [q < _TEST_PINK_MIN ? 0.0 : 1 / sqrt(q) for q in frq]
                    all(iszero, s) &&
                        throw(ArgumentError("The duration is too short for pink noise."))
                    x = irfft(s, n)
                end
                # the same RMS as that of a tone of the same level
                x .*= sqrt(1 / 2) / sqrt(mean(abs2, x))
            end
            x .*= a
            if !isnothing(f["modulation"])
                # starts at the minimum; the maximum has the level of the sound
                m = f["depth"]
                x .*= (1 .- m .* cospi.(2 .* f["modulation"] .* t)) ./ (1 + m)
            end
        end
        y = [x x]
    end
    # raised-cosine ramps
    n_ramp = min(round(Int64, get(f, "ramp", 0.0) * rate), size(y, 1) ÷ 2)
    for i = 1:n_ramp
        g = sinpi((i - 0.5) / n_ramp / 2)^2
        y[i, :] .*= g
        y[end - i + 1, :] .*= g
    end
    f["ear"] == "left" && (y[:, 2] .= 0)
    f["ear"] == "right" && (y[:, 1] .= 0)
    return permutedims(Float32.(clamp.(y, -1, 1)))
end

# --- playback ---

# state of a played sound
const _PLAY_WAITING = 0
const _PLAY_ON = 1
const _PLAY_DONE = 2

# sound given to the audio stream; times in s of time_ns()
mutable struct _TestPlay
    const data::Matrix{Float32}
    const left::Float32     # volume
    const right::Float32
    const target::Float64   # requested onset
    const row::Int64        # row in the log
    pos::Int64              # samples already played
    fade::Int64             # samples of the fade out already played
    onset::Float64
    @atomic state::Int64
    @atomic stop::Bool
end

mutable struct _TestSlot
    @atomic play::Union{Nothing, _TestPlay}
end

mutable struct _TestAudio
    const simulated::Bool           # hidden window: no device
    stream::Ptr{Cvoid}              # NULL: closed
    device::String
    rate::Float64
    latency::Float64
    slots::Vector{_TestSlot}
    pending::Vector{_TestPlay}      # sounds that have not ended, used by the test only
    # sounds requested before the onset of their stimuli, used by the test only
    next::Vector{TESTSOUND}         # empty: none
    next_t::Float64                 # expected onset of the stimuli, s from the opening of the window
    next_row::Int64                 # first row in the log (0: none)
    shifted::Int64                  # presentations whose stimuli appeared at another refresh
    prolonged::Int64                # presentations prolonged by _test_sound_hold!()
    # used by the audio thread
    n::Int64                        # samples played since the opening of the stream
    t0::Float64                     # time when the first sample was heard
    k::Int64                        # calls averaged in t0
    off::Int64                      # samples since the reported times do not agree with t0
    @atomic gaps::Int64             # interruptions of the stream
    @atomic quit::Bool
end

_TestAudio(simulated::Bool, device::String, rate::Float64, latency::Float64) = _TestAudio(
    simulated, C_NULL, device, rate, latency,
    [_TestSlot(nothing) for _ = 1:_TEST_SOUND_SLOTS],
    _TestPlay[], TESTSOUND[], NaN, 0, 0, 0, 0, NaN, 0, 0, 0, false,
)

# open streams: not freed while the driver uses them, even if the window was not closed
const _TEST_AUDIO_OPEN = _TestAudio[]

# mix `n` samples (interleaved channels) of all sounds; the first one is heard at the time `t`
function _test_mix!(a::_TestAudio, out::Ptr{Float32}, n::Int64, t::Float64)::Nothing
    for i = 1:(2 * n)
        unsafe_store!(out, 0.0f0, i)
    end
    n_fade = max(1, unsafe_trunc(Int64, _TEST_SOUND_FADE * a.rate))
    for slot in a.slots
        p = @atomic slot.play
        p === nothing && continue
        stop = @atomic p.stop
        i0 = 0 # samples before the onset
        if p.pos == 0
            if stop
                # stopped before the onset
                @atomic p.state = _PLAY_DONE
                @atomic slot.play = nothing
                continue
            end
            d = (p.target - t) * a.rate
            d >= n - 0.5 && continue
            i0 = d > 0 ? unsafe_trunc(Int64, d + 0.5) : 0
            p.onset = t + i0 / a.rate
            @atomic p.state = _PLAY_ON
        end
        len = size(p.data, 2)
        m = min(n - i0, len - p.pos)
        for i = 1:m
            g = 1.0f0
            if stop
                p.fade += 1
                g = 1.0f0 - Float32(p.fade / n_fade)
                if g <= 0
                    m = i - 1
                    break
                end
            end
            j = 2 * (i0 + i) - 1
            k = p.pos + i
            @inbounds l, r = p.data[1, k], p.data[2, k]
            unsafe_store!(out, unsafe_load(out, j) + g * p.left * l, j)
            unsafe_store!(out, unsafe_load(out, j + 1) + g * p.right * r, j + 1)
        end
        p.pos += m
        if p.pos >= len || p.fade >= n_fade
            @atomic p.state = _PLAY_DONE
            @atomic slot.play = nothing
        end
    end
    for i = 1:(2 * n)
        unsafe_store!(out, clamp(unsafe_load(out, i), -1.0f0, 1.0f0), i)
    end
    return nothing
end

# time when the first sample of the stream was heard, from the time `t` reported for the current
# sample. The reports of the sound server wander by several ms within seconds, although no sample
# is lost: they are averaged over 10 s. A lasting difference is an interruption of the stream.
function _test_audio_clock!(a::_TestAudio, t::Float64, n::Int64)::Nothing
    t -= a.n / a.rate
    a.k += 1
    if isnan(a.t0)
        a.t0 = t
        a.k = 1
    elseif abs(t - a.t0) > 0.01
        a.off += n
        if a.off > 0.1 * a.rate
            a.t0 = t
            a.k = 1
            a.off = 0
            @atomic a.gaps += 1
        end
    else
        a.off = 0
        a.t0 += max(1 / a.k, n / (10 * a.rate)) * (t - a.t0)
    end
    return nothing
end

struct _PaTimes
    input::Cdouble
    current::Cdouble
    output::Cdouble
end

# called by the audio driver
function _test_audio_callback(
    ::Ptr{Cvoid},
    out::Ptr{Cvoid},
    n::Culong,
    times::Ptr{_PaTimes},
    ::Culong,
    data::Ptr{Cvoid},
)::Cint
    a = unsafe_pointer_to_objref(data)::_TestAudio
    now = time_ns() / 1e9
    n = n % Int64
    x = unsafe_load(times)
    d = x.output - x.current
    # not reported by some drivers
    0 < d < 1 || (d = a.latency)
    _test_audio_clock!(a, now + d, n)
    _test_mix!(a, Ptr{Float32}(out), n, a.t0 + a.n / a.rate)
    a.n += n
    return (@atomic a.quit) ? Cint(1) : Cint(0) # paComplete, paContinue
end

# is it a sound card used directly, without the sound server? (names given by ALSA)
_test_audio_card(name::String)::Bool = occursin(r"\(hw:\d+,\d+\)$", name)

# position of the default output in `names`; `i`: the one chosen by PortAudio. If ALSA cannot open its
# "default" device (Linux with pipewire-alsa: its plugin is not in alsa_plugins_jll), it is the first
# sound card, often HDMI: the sound server is used instead
function _test_audio_default(names::Vector{String}, i::Int64)::Int64
    _test_audio_card(names[i]) || return i
    k = findfirst(in(("default", "pulse", "pipewire")), names)
    return isnothing(k) ? i : k
end

# number of the output device; name: "": the default one
function _test_audio_device(name::String)::Cint
    if name == ""
        i = @ccall libportaudio.Pa_GetDefaultOutputDevice()::Cint
        i >= 0 || throw(ArgumentError("No sound output is available."))
        Sys.islinux() || return i
        n = @ccall libportaudio.Pa_GetDeviceCount()::Cint
        # inputs cannot be used
        all_names = map(0:(n - 1)) do j
            d = _test_pa_device(j)
            return d.max_output_channels >= 2 ? unsafe_string(d.name) : ""
        end
        k = _test_audio_default(all_names, Int64(i) + 1)
        _test_audio_card(all_names[k]) && _warn(
            "The sound server is not available, the sound card \"$(all_names[k])\" is used directly: it may be another output than the one set in the system.",
        )
        return Cint(k - 1)
    end
    names = String[]
    for i = 0:((@ccall libportaudio.Pa_GetDeviceCount()::Cint) - 1)
        d = _test_pa_device(i)
        d.max_output_channels >= 2 || continue
        push!(names, unsafe_string(d.name))
        names[end] == name && return i
    end
    return throw(
        ArgumentError(
            "Unknown sound output \"$name\" (available: \"$(join(names, "\", \""))\").",
        ),
    )
end

# open the audio stream; `simulated`: no device is used; `settle`: time for the clock of the stream
# to settle, s (not needed if the time of the onset does not matter)
function _test_audio_open(
    name::String,
    latency::Float64,
    simulated::Bool;
    settle::Float64 = 0.5,
)::_TestAudio
    simulated && return _TestAudio(true, "", 48000.0, latency)
    _test_pa_init()
    i = _test_audio_device(name)
    d = _test_pa_device(i)
    # ALSA reports 44100 Hz for the sound server, which works at 48000 Hz
    rate = Sys.islinux() ? 48000.0 : d.rate
    a = _TestAudio(false, unsafe_string(d.name), rate, latency)
    callback = @cfunction(
        _test_audio_callback,
        Cint,
        (Ptr{Cvoid}, Ptr{Cvoid}, Culong, Ptr{_PaTimes}, Culong, Ptr{Cvoid}),
    )
    par = Ref(_PaStreamParameters(i, 2, _PA_FLOAT32, latency, C_NULL))
    stream = Ref{Ptr{Cvoid}}(C_NULL)
    push!(_TEST_AUDIO_OPEN, a)
    try
        # `a` is kept by _TEST_AUDIO_OPEN; 0 samples per buffer: chosen by the library
        _test_pa(
            @ccall libportaudio.Pa_OpenStream(
                stream::Ref{Ptr{Cvoid}},
                C_NULL::Ptr{Cvoid},
                par::Ref{_PaStreamParameters},
                rate::Cdouble,
                0::Culong,
                0::Culong,
                callback::Ptr{Cvoid},
                pointer_from_objref(a)::Ptr{Cvoid},
            )::Cint
        )
        a.stream = stream[]
        # not an ordinary ccall: it waits for the audio thread, which may wait for the end of a
        # garbage collection, which waits for this thread
        _test_pa(
            @threadcall(
                (:Pa_StartStream, libportaudio),
                Cint,
                (Ptr{Cvoid},),
                a.stream
            ),
        )
        a.latency = unsafe_load(
            @ccall libportaudio.Pa_GetStreamInfo(a.stream::Ptr{Cvoid})::Ptr{_PaStreamInfo}
        ).output_latency
        # the reported times need some time to settle
        t = time()
        while a.n <= settle * rate
            time() - t < 5 ||
                throw(ArgumentError("The sound output \"$(a.device)\" does not respond."))
            sleep(0.01)
        end
        @atomic a.gaps = 0
    catch
        _test_audio_close!(a)
        rethrow()
    end
    return a
end

# stop all sounds and close the stream
function _test_audio_close!(a::_TestAudio)::Nothing
    if a.stream != C_NULL
        if any(p -> (@atomic p.state) == _PLAY_ON, a.pending)
            foreach(p -> (@atomic p.stop = true), a.pending)
            sleep(_TEST_SOUND_FADE + 2 * a.latency)
        end
        # ended by the callback: afterwards the audio thread does not run any Julia code
        @atomic a.quit = true
        t = time()
        while (@ccall libportaudio.Pa_IsStreamActive(a.stream::Ptr{Cvoid})::Cint) == 1 &&
              time() - t < 2
            sleep(0.005)
        end
        @threadcall(
            (:Pa_CloseStream, libportaudio),
            Cint,
            (Ptr{Cvoid},),
            a.stream
        )
        a.stream = C_NULL
    end
    filter!(x -> x !== a, _TEST_AUDIO_OPEN)
    return nothing
end

# play samples (samples × 1 or 2 channels, in [-1, 1]) at the sampling rate `fs` outside of a test and
# wait until they end
function _sound_play(y::AbstractVecOrMat{<:Real}, fs::Real)::Nothing
    # nobody waits for the onset: a long latency, so that the sound is not interrupted
    a = _test_audio_open("", 0.1, false; settle = 0.0)
    try
        f = Dict{String, Any}("file" => "", "level" => 0.0, "ear" => "both")
        x = _test_sound_data(
            f,
            a.rate,
            (Matrix{Float64}(reshape(y, size(y, 1), :)), Float64(fs)),
        )
        # onset in the past: as soon as possible
        p = _TestPlay(x, 1, 1, 0, 0, 0, 0, NaN, _PLAY_WAITING, false)
        push!(a.pending, p)
        @atomic a.slots[1].play = p
        t = time() + size(x, 2) / a.rate + 5
        while (@atomic p.state) != _PLAY_DONE
            time() < t ||
                throw(ArgumentError("The sound output \"$(a.device)\" does not respond."))
            sleep(0.01)
        end
        # its last samples are not heard yet, and would be lost when the stream is closed
        sleep(2 * a.latency)
    finally
        _test_audio_close!(a)
    end
    return nothing
end

# --- sounds in the test window ---

# audio stream of the window, opened when it is used for the first time
function _test_audio!(w::TESTWINDOW)::_TestAudio
    isnothing(w.audio) || return w.audio
    a = _test_audio_open(
        w.header[:sound_device]::String,
        w.header[:sound_latency]::Float64,
        !w.screen.config.visible,
    )
    w.audio = a
    w.header[:sound_device] = a.device
    w.header[:sound_rate] = a.rate
    w.header[:sound_latency] = a.latency
    return a
end

# Times of the sounds are those when they are heard: reported by the sound system + the measured delay
# of the output (sound card, headphones), relative to the light of the monitor

# measured delay of the output
_test_sound_output(w::TESTWINDOW)::Float64 = w.header[:sound_output_delay]::Float64

# the shortest time from the request to the onset of a sound: the driver asks for the samples up to
# about 1.5 × latency in advance; also the constant time between a flip and the sound that belongs to
# it, if the sound has no `delay`
_test_sound_delay(w::TESTWINDOW)::Float64 =
    max(0.0, 2 * w.header[:sound_latency]::Float64 + _test_sound_output(w))

# sounds that must be requested before the onset of their stimuli
_test_sound_early(w::TESTWINDOW, s::TESTSOUND)::Bool =
    get(s.fields, "delay", nothing) isa Float64 && s.fields["delay"] < _test_sound_delay(w)
_test_sound_early(w::TESTWINDOW, sounds::Vector{TESTSOUND})::Vector{TESTSOUND} =
    TESTSOUND[s for s in sounds if _test_sound_early(w, s)]

# play a sound together with the stimuli that appear at the time `onset`
function _test_play_with!(w::TESTWINDOW, s::TESTSOUND, onset::Float64)::Nothing
    d = get(s.fields, "delay", nothing)
    return _test_play!(w, s, onset + (d isa Float64 ? d : _test_sound_delay(w)))
end

# number of frames from the request to the onset of the stimuli
function _test_sound_lead(w::TESTWINDOW, sounds::Vector{TESTSOUND})::Int64
    d = minimum(s -> s.fields["delay"]::Float64, sounds)
    return ceil(Int64, (_test_sound_delay(w) - d) * w.refresh_rate - 1e-6)
end

# request the sounds of stimuli that will appear `n` refreshes after the last flip
function _test_sound_next!(w::TESTWINDOW, sounds::Vector{TESTSOUND}, n::Int64)::Float64
    a = w.audio::_TestAudio
    a.next = sounds
    a.next_t = w.flips[end] + n / w.refresh_rate
    a.next_row = w.sync === :none ? 0 : nrow(w.sounds) + 1
    foreach(s -> _test_play_with!(w, s, a.next_t), sounds)
    return a.next_t
end

# were these sounds requested during the preceding presentation? A request for other ones (a script
# showed something else than announced) is no longer valid; its sounds are heard
function _test_sound_requested!(w::TESTWINDOW, sounds::Vector{TESTSOUND})::Bool
    isnothing(w.audio) && return false
    a = w.audio::_TestAudio
    isempty(a.next) && return false
    length(a.next) == length(sounds) && all(a.next .=== sounds) && return true
    w.sync === :none || (a.shifted += 1)
    _test_sound_forget!(a)
    return false
end

# the sounds were not requested during the preceding presentation, because its end was not known:
# prolong it by the time that they need
function _test_sound_hold!(w::TESTWINDOW, sounds::Vector{TESTSOUND})::Nothing
    n = _test_sound_lead(w, sounds)
    pending, w.pending = w.pending, 0
    w.sync === :none || nrow(w.events) == 0 || ((w.audio::_TestAudio).prolonged += 1)
    foreach(p -> p.visible = true, w.shown)
    try
        # the time of the last flip is not known exactly enough after a pause
        _test_flip_check!(w)
        pending > 0 && (w.events[pending, :dropped] += w.dropped[end])
        t = _test_sound_next!(w, sounds, n)
        while t - w.flips[end] > 1.5 / w.refresh_rate
            _test_flip_check!(w)
            pending > 0 && (w.events[pending, :dropped] += w.dropped[end])
        end
    finally
        foreach(p -> p.visible = false, w.shown)
        # otherwise closed after ESC
        isnothing(w.screen) || (w.pending = pending)
    end
    return nothing
end

# the stimuli whose sounds were already requested have appeared
function _test_sound_shown!(w::TESTWINDOW, onset::Float64)::Nothing
    a = w.audio::_TestAudio
    # a dropped frame: the sound was heard at the expected time, the stimuli later
    w.sync !== :none && abs(onset - a.next_t) > 0.5 / w.refresh_rate && (a.shifted += 1)
    if a.next_row > 0
        # requested during the preceding trial
        for i = a.next_row:(a.next_row + length(a.next) - 1)
            w.sounds.block[i] = w.block
            w.sounds.trial[i] = w.trial
        end
    end
    return _test_sound_forget!(a)
end

function _test_sound_forget!(a::_TestAudio)::Nothing
    a.next = TESTSOUND[]
    a.next_t = NaN
    a.next_row = 0
    return nothing
end

# create a sound at the sampling rate of the audio stream; `wav`: content of the file
function _test_sound(
    w::TESTWINDOW,
    f::Dict{String, Any},
    wav = nothing;
    label::String = _test_sound_label(f),
)::TESTSOUND
    haskey(f, "file") && isnothing(wav) && (wav = _test_sound_load(f["file"]))
    c = get(w.header, :sound_calibration, nothing)
    f = merge(
        f,
        Dict("level" => _test_sound_level(f, isnothing(c) ? c : (c[1], c[2]), wav)),
    )
    rate = _test_audio!(w).rate
    return TESTSOUND(label, _test_sound_data(f, rate, wav), rate, f)
end

function _test_check_sound(w::TESTWINDOW, s::TESTSOUND)::Nothing
    s.rate == _test_audio!(w).rate || throw(
        ArgumentError(
            "The sound \"$(s.label)\" was created for another sampling rate; use test_sound!() with this window.",
        ),
    )
    return nothing
end

# play a sound that is heard at the time `t` (s from the opening of the window); `left`, `right`:
# change of its volume
function _test_play!(
    w::TESTWINDOW,
    s::TESTSOUND,
    t::Float64,
    left::Float64 = 1.0,
    right::Float64 = 1.0,
)::Nothing
    a = _test_audio!(w)
    l, r = get(s.fields, "volume", (1.0, 1.0))::Tuple{Float64, Float64}
    left, right = left * l, right * r
    rehearsal = w.sync === :none
    p = _TestPlay(
        s.data, left, right, w.t0 / 1e9 + t - _test_sound_output(w),
        rehearsal ? 0 : nrow(w.sounds) + 1,
        0, 0, NaN, _PLAY_WAITING, false,
    )
    rehearsal && return nothing
    if !a.simulated
        i = findfirst(x -> (@atomic x.play) === nothing, a.slots)
        isnothing(i) && throw(
            ArgumentError(
                "At most $_TEST_SOUND_SLOTS sounds can be played at the same time.",
            ),
        )
        @atomic a.slots[i].play = p
    end
    push!(a.pending, p)
    push!(w.sounds, (w.block, w.trial, s.label, NaN, NaN, left, right))
    return nothing
end

# write the onsets and durations of the sounds to the log
function _test_sound_log!(w::TESTWINDOW)::Nothing
    isnothing(w.audio) && return nothing
    a = w.audio::_TestAudio
    isempty(a.pending) && return nothing
    if a.simulated
        # the clock is used instead of the audio stream
        now = time_ns() / 1e9
        for p in a.pending
            stop = @atomic p.stop
            if isnan(p.onset) && now >= p.target && !stop
                p.onset = p.target
                @atomic p.state = _PLAY_ON
            end
            len = size(p.data, 2)
            p.pos =
                isnan(p.onset) ? 0 : clamp(round(Int64, (now - p.onset) * a.rate), 0, len)
            (stop || p.pos == len) && (@atomic p.state = _PLAY_DONE)
        end
    end
    onset = w.sounds.onset::Vector{Float64}
    duration = w.sounds.duration::Vector{Float64}
    for p in a.pending
        state = @atomic p.state
        state == _PLAY_WAITING && continue
        # onset of the window in s of time_ns()
        isnan(onset[p.row]) &&
            (onset[p.row] = p.onset - w.t0 / 1e9 + _test_sound_output(w))
        state == _PLAY_DONE && (duration[p.row] = p.pos / a.rate)
    end
    filter!(p -> (@atomic p.state) != _PLAY_DONE, a.pending)
    return nothing
end

# after a garbage collection, which interrupts the stream: wait until the clock of the sound is
# correct again; an interruption before the first sound is not reported
function _test_sound_settle!(w::TESTWINDOW)::Nothing
    isnothing(w.audio) && return nothing
    a = w.audio::_TestAudio
    a.simulated && return nothing
    sleep(0.2)
    nrow(w.sounds) == 0 && (@atomic a.gaps = 0)
    return nothing
end

# end the sounds of a window that is being closed
function _test_sound_close!(w::TESTWINDOW)::Nothing
    isnothing(w.audio) && return nothing
    a = w.audio::_TestAudio
    foreach(p -> (@atomic p.stop = true), a.pending)
    try
        _test_audio_close!(a)
    finally
        _test_sound_log!(w)
        w.header[:sound_gaps] = @atomic a.gaps
        w.header[:sound_shifted] = a.shifted
        w.header[:sound_prolonged] = a.prolonged
        w.audio = nothing
        w.header[:sound_gaps] > 0 && _warn(
            "The sound was interrupted $(w.header[:sound_gaps]) time(s) during the test: increase its latency.",
        )
    end
    return nothing
end
