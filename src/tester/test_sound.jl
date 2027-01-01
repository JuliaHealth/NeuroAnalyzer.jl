export test_sound!
export test_play!
export test_stop!

"""
    test_sound!(w; <keyword arguments>)

Create a sound to be played with `test_play!()` or together with stimuli with `test_show!()`. For Julia scripts: these are the same sounds as in experiment files (`type = "sound"`, see `test_load()`).

The first sound opens the sound output, which takes about 1 s: create all sounds before the first trial.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `file::String`: WAV file (1 or 2 channels, any sampling rate), or:
- `style::String="tone"`: `"tone"` (sine), `"white"` or `"pink"` (noise with normal distribution; pink: from $(round(Int64, _TEST_PINK_MIN)) Hz) or `"click"` (rectangular, $(round(Int64, _TEST_CLICK * 1e6)) μs)
- `duration::Real`: duration in seconds; required for tones, noise and trains of clicks
- `frequency::Real`: frequency of the tone in Hz
- `ramp::Real`: duration of the rise and of the fall (raised cosine) in seconds; default: 0.01 (for a file: 0); without ramps a tone starts and ends with an audible click
- `level::Real`: level in dB, ≤ 0; 0: a tone with the largest possible amplitude; noise has the same RMS amplitude as a tone of the same level (at most -10 dB), a click the same peak; for a file: change of its level (default: 0); default: -20
- `level_spl::Real`: instead of `level`: sound pressure level in dB SPL; requires the calibration of the output, see Notes. For a file: level of the RMS amplitude of the whole file (louder channel); for a click: peak equivalent level (dB peSPL)
- `ear::String="both"`: `"both"`, `"left"` or `"right"`
- `volume::Union{Real, Tuple{Real, Real}}=1`: volume, 0 to 1 (factor of the amplitude), or volumes of the left and right channel
- `position::Tuple{Real, Real}`: position of the source around the head seen from above, `(x, y)`, -0.5 to 0.5 (`(0, 0)`: center of the head, `x > 0`: right, `y > 0`: front), as in `avh()`: louder in the closer ear, quieter with the distance; for headphones. The time difference between the ears is not simulated
- `delay::Real`: onset in seconds after that of the stimuli in `test_show!()` or in an experiment file; 0: exactly together. Default: 2 × latency, see Notes
- `modulation::Real`: amplitude modulation of a tone or noise in Hz, e.g. 40 for the auditory steady-state response (ASSR); it starts at the minimum
- `depth::Real=1`: depth of the modulation, 0 to 1
- `rate::Real`: train of clicks: clicks per second; `duration` is then the duration of the train
- `seed::Int64=1`: noise: the same seed gives the same samples
- `label::String=""`: name in the log; default: the name of the file or the style

# Returns

- `s::NeuroAnalyzer.TESTSOUND`

# Notes

- Timing: the sound output has a latency (`sound_latency` of `test_window()`, default: $_TEST_SOUND_LATENCY s; the sound system may use a longer one: `w.header[:sound_latency]`). Sounds given to `test_show!()` or in an experiment file start 2 × latency after the onset of the stimuli, always the same time, so that this delay can be subtracted. A shorter latency makes interruptions of the sound more likely; their number is saved in the log (`sound_gaps`).
- With a shorter `delay`, e.g. 0, the sound is requested before the onset of its stimuli, for the expected time of the flip. In experiment files this is done during the preceding step; if its end is not known (it ends with a response, or feedback follows) or it is shorter than 2 × latency, its last picture stays on the screen longer (3 frames at 60 Hz). In scripts: see `next_sound` of `test_show!()`. If a frame is dropped just before the onset, the sound is heard before the stimuli; the number of such presentations is saved in the log (`sound_shifted`), as well as that of the prolonged ones (`sound_prolonged`).
- Delay of the output: record the light (photodiode) and the sound (microphone) of stimuli with `delay = 0`, and give the mean difference (sound - light) as `sound_output_delay` of `test_window()` or `output_delay` in `settings.toml`. The sounds are then requested earlier by this time, and the onsets in `w.sounds` include it.
- Calibration: play a tone, e.g. 1000 Hz with `level = -20`, measure it with a sound level meter (headphones: with an ear simulator or a coupler) and give both values as `sound_calibration` of `test_window()` or `calibration` in `settings.toml`. It is valid for this volume of the system and these headphones; the level at other frequencies depends on the headphones.
- The onsets in `w.sounds` are calculated from the times reported by the sound system. The number of samples between sounds is exact, but the reported times may be wrong by a few ms, and without `sound_output_delay` they do not include the delay of the converter, of wireless headphones (often more than 100 ms) and of the way from a loudspeaker (3 ms per m).
- Linux: the default output is that of the sound server (PulseAudio or PipeWire). If it is not available, a sound card is used directly, with a warning.
- `level` is relative: the sound pressure level (dB SPL) depends on the volume of the system and on the headphones. `Warning:` start with a low volume; loud sounds damage the hearing.

# See also

`test_play!()`, `test_stop!()`, `test_show!()`

# Examples

```julia
w = test_window() do w
    standard = test_sound!(w; frequency = 1000, duration = 0.1)
    deviant = test_sound!(w; frequency = 1200, duration = 0.1)
    test_prepare!(w)
    for i = 1:100
        test_show!(w; duration = 0.6, sound = mod(i, 8) == 0 ? deviant : standard)
    end
end
w.sounds
```
"""
function test_sound!(
    w::NA.TESTWINDOW;
    label::String = "",
    kwargs...,
)::NA.TESTSOUND
    _test_check_open(w)
    d = Dict{String, Any}(
        string(k) => v isa Symbol ? string(v) : v isa Tuple ? collect(Any, v) : v for
        (k, v) in kwargs
    )
    _test_check_fields(d, _TEST_FIELDS.sound, "sound")
    f = _test_sound_fields(d, pwd(), "sound")
    return label == "" ? _test_sound(w, f) : _test_sound(w, f; label = label)
end

"""
    test_play!(w, s; <keyword arguments>)

Play a sound. The function returns immediately; several sounds can be played at the same time. In a test with visual stimuli use the argument `sound` of `test_show!()`, which gives a constant time between the stimulus and the sound.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`
- `s::NeuroAnalyzer.TESTSOUND`: sound created with `test_sound!()`
- `volume::Union{Real, Tuple{Real, Real}}=1`: volume, 0 to 1 (factor of the amplitude, in addition to the `volume` and `position` of the sound), or volumes of the left and right channel
- `at::Union{Nothing, Real}=nothing`: time of the onset in seconds from the opening of the window (see `test_time()`); if it is too early, the sound starts as soon as possible; default: 2 × latency from now

# Returns

- `Nothing`

The onset and duration of the sound are written to `w.sounds` at the next flip after its onset and end.

# See also

`test_sound!()`, `test_stop!()`, `test_show!()`
"""
function test_play!(
    w::NA.TESTWINDOW,
    s::NA.TESTSOUND;
    volume::Union{Real, Tuple{Real, Real}} = 1,
    at::Union{Nothing, Real} = nothing,
)::Nothing
    _test_check_open(w)
    _test_check_sound(w, s)
    l, r = volume isa Real ? (volume, volume) : volume
    0 <= l <= 1 && 0 <= r <= 1 || throw(ArgumentError("volume must be in [0, 1]."))
    t = isnothing(at) ? _test_time(w) + _test_sound_delay(w) : Float64(at)
    isfinite(t) || throw(ArgumentError("at must be a time in seconds."))
    return _test_play!(w, s, t, Float64(l), Float64(r))
end

"""
    test_stop!(w)

Stop all sounds, with a fade out of $(round(Int64, 1000 * _TEST_SOUND_FADE)) ms. Sounds that have not started yet are not played.

# Arguments

- `w::NeuroAnalyzer.TESTWINDOW`

# Returns

- `Nothing`

# See also

`test_sound!()`, `test_play!()`, `test_show!()`
"""
function test_stop!(w::NA.TESTWINDOW)::Nothing
    _test_check_open(w)
    isnothing(w.audio) && return nothing
    foreach(p -> (@atomic p.stop = true), (w.audio::_TestAudio).pending)
    return nothing
end
