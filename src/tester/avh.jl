export avh

# left and right channel weights of a sound source at (x, y) (normalized head diagram
# coordinates in [-0.5, 0.5]², up = front): power-law attenuation with the distance to each
# simulated ear, the farther ear further attenuated; a source inside the drawn head is equally loud
# in both ears, which is heard inside the head
function _avh_weights(x::Real, y::Real)::Tuple{Float64, Float64}
    dist_exponent = 4 # power applied to (1 - distance) for attenuation
    lateral_atten = 0.75 # quieter-ear reduction when sound is lateralized
    ear_l_x = -0.05 # left-ear x position
    ear_r_x = 0.05 # right-ear x position
    head = (0.056, 0.078) # half of the width and length of the drawn head

    dist_l = sqrt((x - ear_l_x)^2 + y^2)
    dist_r = sqrt((x - ear_r_x)^2 + y^2)
    if (x / head[1])^2 + (y / head[2])^2 <= 1
        # the same as in the center of the head
        d = round((1.0 - ear_r_x)^dist_exponent; digits = 2)
        return (d, d)
    end

    d_l = clamp((1.0 - dist_l)^dist_exponent, 0.0, 1.0)
    d_r = clamp((1.0 - dist_r)^dist_exponent, 0.0, 1.0)
    if d_l > d_r
        d_r = round(d_r * lateral_atten; digits = 2)
    elseif d_r > d_l
        d_l = round(d_l * lateral_atten; digits = 2)
    end
    return (round(d_l; digits = 2), round(d_r; digits = 2))
end

# types of the sounds; whisper, noise and ringing have one sound each
const _AVH_TYPES = ["voice", "whisper", "noise", "ringing"]
const _AVH_FILES = Dict(
    "whisper" => "whisper_2s01fifo",
    "noise"   => "noise_2s01fifo",
    "ringing" => "sine_8k2s01fifo",
)
# voices: files <language>_<m or w>_<01-15>.wav, 5 utterances of each emotional aspect
const _AVH_LANGUAGES = ["EN", "DE", "SP", "PL"]
const _AVH_GENDERS = ["male", "female"]
const _AVH_CHARACTERS = ["negative", "neutral", "positive"]
const _AVH_UTTERANCES = Dict("negative" => 1:5, "positive" => 6:10, "neutral" => 11:15)
# amplitude at the volume of 1 and the channel weight of 1
const _AVH_GAIN = 0.25

# settings chosen by the user; the fields of a voice are missing for the other types
const _AVH_SETTINGS = @NamedTuple{
    type::String,
    language::Union{Missing, String},
    gender::Union{Missing, String},
    character::Union{Missing, String},
    utterance::Union{Missing, String},
    volume::Float64,
    left::Float64,
    right::Float64,
    x::Float64,
    y::Float64,
}

# write the settings, one in each line
function _avh_save(file_name::String, s::NamedTuple)::Nothing
    open(file_name, "w") do f
        for (name, v) in (
            "AH type"              => s.type,
            "AVH language"         => s.language,
            "AVH gender"           => s.gender,
            "AVH emotional aspect" => s.character,
            "AVH utterance"        => s.utterance,
            "distance L"           => s.left,
            "distance R"           => s.right,
            "volume"               => s.volume,
            "position X"           => s.x,
            "position Y"           => s.y,
        )
            println(f, "\"$name\",$(ismissing(v) ? "NA" : v)")
        end
    end
    return nothing
end

# sounds, controls and the picture of the head in a window opened with test_window()
function _avh_build!(
    w::TESTWINDOW,
    language::String;
    rng::AbstractRNG = Random.default_rng(),
)
    # laid out for 1200 × 850 pixels and scaled to the window
    q = min(size(w.scene)[1] / 1200, size(w.scene)[2] / 850)
    text(x, y, str; align = (:left, :center), visible = false) = GLMakie.text!(
        w.scene,
        q * x,
        q * y;
        text = str,
        fontsize = 18 * q,
        color = :black,
        align = align,
        visible = visible,
    )

    loading = text(0, 0, "Loading the sounds"; align = (:center, :center), visible = true)
    test_flip!(w)
    load(name) = test_sound!(
        w;
        file = joinpath(res_path, "avh", "wav", name * ".wav"),
        label = name,
    )
    sounds = Dict(type => load(name) for (type, name) in _AVH_FILES)
    voices = Dict(
        g => [
            load("$(lowercase(language))_$(g == "male" ? "m" : "w")_$(lpad(i, 2, '0'))")
            for i = 1:15
        ] for g in _AVH_GENDERS
    )
    loading.visible = false

    # picture of the head and position of the source on it: -0.5 to 0.5
    side = 800 * q
    x0, y0 = round.((-210 * q, -side / 2))
    picture = GLMakie.image!(
        w.scene,
        (x0, x0 + side),
        (y0, y0 + side),
        rotr90(FileIO.load(joinpath(res_path, "avh", "head.png")));
        interpolate = side != 800,
        visible = false,
    )
    pos = Ref((0.0, 0.0))
    marker_pos = Observable([GLMakie.Point2f(x0 + side / 2, y0 + side / 2)])
    marker = GLMakie.scatter!(
        w.scene,
        marker_pos;
        marker = :circle,
        markersize = 20 * q,
        color = :transparent,
        strokecolor = :red,
        strokewidth = 2 * q,
        visible = false,
    )
    GLMakie.translate!(marker, 0, 0, 1)

    # --- state ---

    volume = Ref(1.0)
    sound = Ref(sounds["whisper"])
    note = text(-585, -250, "")
    note.text = "Click the picture to place the sound source\nPlease use headphones"
    volume_text = text(-585, 40, "Volume: 1.0")

    # --- behavior ---

    chosen(c, values) = values[c.selected]
    # a voice says a random utterance, as the content of hallucinations is unpredictable
    function new_sound!()
        t = chosen(type, _AVH_TYPES)
        sound[] = if t == "voice"
            v = voices[chosen(gender, _AVH_GENDERS)]
            v[rand(rng, _AVH_UTTERANCES[chosen(character, _AVH_CHARACTERS)])]
        else
            sounds[t]
        end
        return nothing
    end
    # a new sound replaces the one that is being played
    function play_sound!()
        test_stop!(w)
        return test_play!(
            w,
            sound[];
            volume = _AVH_GAIN .* volume[] .* _avh_weights(pos[]...),
        )
    end
    play_new!() = (new_sound!(); play_sound!())
    # changes of the volume repeat the same utterance
    function set_volume!(d)
        volume[] = clamp(round(volume[] + d; digits = 1), 0.1, 1.0)
        volume_text.text = "Volume: $(volume[])"
        return play_sound!()
    end
    # click outside the controls
    function place!(x, y)
        p = ((x - x0) / side - 0.5, (y - y0) / side - 0.5)
        all(abs.(p) .<= 0.5) || return nothing
        pos[] = round.(p; digits = 3)
        marker_pos[] = [GLMakie.Point2f(x, y)]
        l, r = _avh_weights(pos[]...)
        note.text = "Sound source: left $l, right $r"
        return play_new!()
    end
    function set_type!(i)
        # the other lists are settings of a voice
        foreach(c -> test_enable!(c, _AVH_TYPES[i] == "voice"), (gender, character))
        return new_sound!()
    end

    # --- controls ---

    choice(f, options, label, y, width; kwargs...) = test_choice!(
        f, w, uppercasefirst.(options);
        label = label, position = (-420 * q, y * q), size = (width * q, 38 * q),
        gap = 6 * q, font_size = 18 * q, kwargs...,
    )
    button(f, label, x, y, width) = test_button!(
        f, w, label;
        position = (x * q, y * q), size = (width * q, 44 * q), font_size = 18 * q,
    )
    type = choice(set_type!, _AVH_TYPES, "type", 325, 162; columns = 2)
    gender = choice(_ -> new_sound!(), _AVH_GENDERS, "gender", 205, 162)
    character = choice(_ -> new_sound!(), _AVH_CHARACTERS, "emotional aspect", 105, 106)
    softer = button(() -> set_volume!(-0.1), "−", -504, 3, 162)
    louder = button(() -> set_volume!(0.1), "+", -336, 3, 162)
    play = button(play_new!, "Play", -504, -85, 162)
    stop = button(() -> test_stop!(w), "Stop", -336, -85, 162)
    finish = button(Returns(nothing), "Finish", -420, -150, 330)
    labels = [
        text(-585, y, str) for (y, str) in (
            385 => "Type", 240 => "Gender", 140 => "Emotional aspect",
        )
    ]
    new_sound!()

    function settings()::_AVH_SETTINGS
        t = chosen(type, _AVH_TYPES)
        voice(x) = t == "voice" ? x : missing
        l, r = _avh_weights(pos[]...)
        return (
            type      = t,
            language  = voice(language),
            gender    = voice(chosen(gender, _AVH_GENDERS)),
            character = voice(chosen(character, _AVH_CHARACTERS)),
            utterance = voice(sound[].label),
            volume    = volume[],
            left      = l,
            right     = r,
            x         = pos[][1],
            y         = pos[][2],
        )
    end

    controls = (; type, gender, character, softer, louder, play, stop, finish)
    return (;
        controls,
        items = (picture, marker, note, volume_text, labels..., controls...),
        place!,
        settings,
        sound,
        area = (x0, y0, side),
    )
end

# run the tool in the window; returns the settings after a click on Finish
function _avh_run!(w::TESTWINDOW, a::NamedTuple)::_AVH_SETTINGS
    test_prepare!(w) do w
        test_play!(w, a.sound[])
        return test_controls!(
            a.place!, w, a.items...;
            end_buttons = a.controls.finish, label = "avh",
        )
    end
    test_controls!(
        a.place!, w, a.items...;
        end_buttons = a.controls.finish, label = "avh",
    )
    return a.settings()
end

"""
    avh(; <keyword arguments>)

**Auditory (Verbal) Hallucination (AVH) Simulator** - a clinical and research tool for recreating auditory hallucinations: the subject changes the type, position and volume of a sound and, for a voice, its gender and emotional content, until it resembles what they hear. The language of the voices is set by the examiner.

The tool is shown in the window of NeuroTester (see `test_window()`): by default full screen, operated with the mouse. The button **Finish** ends it and returns the settings; `ESC` closes the window without returning or saving them.

`Warning:` **headphones are required**, as the position of the sound is given by the balance between the ears. Start with a low volume of the system: recreated hallucinations may be distressing.

# Arguments

- `language::String="EN"`: language of the voices: `"EN"` (English), `"DE"` (German), `"SP"` (Spanish) or `"PL"` (Polish)
- `file_name::String=""`: CSV file for the settings, one in each line; empty: they are only returned
- `overwrite::Bool=false`: overwrite an existing file
- `fullscreen::Bool=true`: full screen; `false`: a window of 1200 × 850 pixels
- `monitor::Int64=0`: number of the monitor (0: primary monitor)
- `sound_device::String=""`: name of the sound output, see `test_sound!()`; empty: the default output of the system
- `sound_latency::Real=$_TEST_SOUND_LATENCY`: latency of the sound in seconds, see `test_sound!()`
- `rng::AbstractRNG=Random.default_rng()`: random number generator choosing the utterances; for the same ones in each run use e.g. `Random.Xoshiro(1)`

# Returns

`nothing` after `ESC`, otherwise a `NamedTuple`:

| Field       | Type      | Description                                                                     |
|-------------|-----------|---------------------------------------------------------------------------------|
| `type`      | `String`  | `"voice"`, `"whisper"`, `"noise"` or `"ringing"`                                |
| `language`  | `String`  | `"EN"`, `"DE"`, `"SP"` or `"PL"`; `missing` if the type is not a voice          |
| `gender`    | `String`  | `"male"` or `"female"`; as above                                                |
| `character` | `String`  | emotional aspect: `"negative"`, `"neutral"` or `"positive"`; as above           |
| `utterance` | `String`  | name of the last chosen recording, e.g. `"en_m_03"`; as above                   |
| `volume`    | `Float64` | 0.1 to 1.0                                                                      |
| `left`      | `Float64` | weight of the left channel, given by the position of the source                 |
| `right`     | `Float64` | weight of the right channel                                                     |
| `x`, `y`    | `Float64` | position of the source on the picture, -0.5 to 0.5; (0, 0): center of the head; x to the right, y to the front |

# Details

- Types: voice (a recorded utterance), whisper (unintelligible), broadband noise and ringing (8000 Hz tone, tinnitus). All sounds have the same loudness.
- Each gender and emotional aspect has 5 utterances in each language. **Play** and a click on the picture choose one of them at random, as the content of hallucinations is unpredictable; a change of the volume repeats the current one.
- A click on the picture (view from above, nose up) places the source of the sound. The weight of each channel is `(1 − d)⁴`, where `d` is the distance to the ear; for the farther ear it is multiplied by 0.75. A source inside the drawn head has the same weight in both channels (0.81), so that the sound is heard inside the head; this is the position at the start.
- The amplitude of each channel is the sound × volume × weight × $_AVH_GAIN.

# See also

`test_sound!()`
"""
function avh(;
    language::String = "EN",
    file_name::String = "",
    overwrite::Bool = false,
    fullscreen::Bool = true,
    monitor::Int64 = 0,
    sound_device::String = "",
    sound_latency::Real = _TEST_SOUND_LATENCY,
    rng::AbstractRNG = Random.default_rng(),
)::Union{Nothing, _AVH_SETTINGS}
    language in _AVH_LANGUAGES ||
        throw(ArgumentError("language must be one of: $(join(_AVH_LANGUAGES, ", "))."))
    # checked before the test, so that its result is not lost
    if file_name != ""
        dir = dirname(abspath(file_name))
        isdir(dir) || throw(ArgumentError("Folder $dir does not exist."))
        isfile(file_name) && !overwrite &&
            throw(
                ArgumentError(
                    "File $file_name already exists; use overwrite=true to overwrite.",
                ),
            )
    end

    s = Ref{Union{Nothing, _AVH_SETTINGS}}(nothing)
    test_window(;
        fullscreen = fullscreen,
        size = (1200, 850),
        monitor = monitor,
        bg = :white,
        cursor = true,
        sound_device = sound_device,
        sound_latency = sound_latency,
    ) do w
        return s[] = _avh_run!(w, _avh_build!(w, language; rng = rng))
    end
    if !isnothing(s[]) && file_name != ""
        try
            _avh_save(file_name, s[])
        catch err
            # the settings are still returned
            _warn("File $file_name cannot be saved: $(sprint(showerror, err))")
        end
    end
    return s[]
end
