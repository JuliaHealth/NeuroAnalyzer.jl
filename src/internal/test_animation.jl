# visual stimuli of NeuroTester that change in time: drifting gratings, dynamic noise, sinusoidal
# flicker, motion, random dots and movies (see test_load())
#
# The appearance depends only on the number of refreshes since the onset, not on the number of drawn
# frames: after a dropped frame the stimulus goes on where it should be.

# --- stimuli calculated by the graphics card ---

# A picture of the full screen is too large to be calculated and sent to the graphics card in each
# frame (about 15 ms). The plot is an image of Makie, of which only the function that gives the color
# of a pixel is replaced, so that the position, order and visibility are those of any other plot.
const _TEST_STIMULUS_SHADER = """
in vec3 o_uv;
flat in uvec2 o_id;

uniform sampler2D image;
uniform int kind;               // 0: the image, 1: grating, 2: noise
uniform vec2 dims;              // size in pixels
uniform int mask;               // 0: none, 1: ellipse, 2: gauss
uniform float mask_sd;          // pixels
uniform float opacity;
uniform vec3 color_mean;
uniform vec3 color_amplitude;
uniform float contrast;
uniform vec2 frequency;         // grating: cycles per pixel in x and y
uniform float phase;            // cycles
uniform int is_square;
uniform float element;          // noise: size of an element in pixels
uniform int noise_style;        // 0: binary, 1: uniform, 2: gauss
uniform uint noise_key;         // different in each picture

const float TAU = 6.28318530717958647693;

void write2framebuffer(vec4 color, uvec2 id);

// random numbers: pcg3d (Jarzynski and Olano 2020), the same as _test_pcg3d() in Julia
uvec3 pcg3d(uvec3 v)
{
    v = v * 1664525u + 1013904223u;
    v.x += v.y * v.z;
    v.y += v.z * v.x;
    v.z += v.x * v.y;
    v ^= v >> 16u;
    v.x += v.y * v.z;
    v.y += v.z * v.x;
    v.z += v.x * v.y;
    return v;
}

float noise(uvec2 cell)
{
    uvec3 r = pcg3d(uvec3(cell, noise_key));
    if (noise_style == 0)
        return (r.x >> 31u) == 1u ? 1.0 : -1.0;
    // 24 bits: exact numbers
    float u = float(r.x >> 8u) / 16777216.0;
    if (noise_style == 1)
        return 2.0 * u - 1.0;
    float n = sqrt(-2.0 * log(u + 1.0 / 16777216.0)) * cos(TAU * float(r.y >> 8u) / 16777216.0);
    return clamp(n, -1.0 / contrast, 1.0 / contrast);
}

void main(void)
{
    vec2 pos = o_uv.xy * dims;      // from the corner
    vec2 c = pos - dims / 2.0;      // from the center
    vec4 color;
    if (kind == 0) {
        color = texture(image, o_uv.xy);
    } else {
        float p;
        if (kind == 1) {
            p = cos(TAU * fract(dot(c, frequency) + phase));
            // tolerance: the same sign in all pixels of an edge
            if (is_square == 1)
                p = p >= -1e-4 ? 1.0 : -1.0;
        } else {
            p = noise(uvec2(floor(pos / element)));
        }
        color = vec4(clamp(color_mean + contrast * p * color_amplitude, 0.0, 1.0), 1.0);
    }
    if (mask == 1)
        color.a *= clamp((1.0 - length(2.0 * c / dims)) * min(dims.x, dims.y) / 2.0 + 0.5, 0.0, 1.0);
    else if (mask == 2)
        color.a *= exp(-dot(c, c) / (2.0 * mask_sd * mask_sd));
    color.a *= opacity;
    write2framebuffer(color, o_id);
}
"""

# program of the graphics card that draws an image with the function above; `old`: that of Makie
function _test_program(w::TESTWINDOW, old, names::Vector{String})
    GLA = GLMakie.GLAbstraction
    cache = w.screen.shader_cache
    # destroyed with the window
    return get!(cache.program_cache, (:neurotester, old.id)) do
        source(s) = String(copy(s.source))
        k = findfirst(s -> endswith(string(s.name), "mesh.frag"), old.shader)
        version = first(split(source(old.shader[k]), '\n'))
        shader = GLA.compile_shader(
            cache.context,
            GLMakie.ShaderSource(
                GLMakie.GL_FRAGMENT_SHADER,
                "",
                "neurotester_stimulus.frag",
            ),
            version * "\n" * _TEST_STIMULUS_SHADER,
        )
        shaders = [i == k ? shader : s for (i, s) in enumerate(old.shader)]
        id = GLA.createprogram()
        foreach(s -> GLMakie.glAttachShader(id, s.id), shaders)
        # the vertices stay connected to the same inputs
        for n in names
            loc = GLMakie.glGetAttribLocation(old.id, n)
            loc >= 0 && GLMakie.glBindAttribLocation(id, loc, n)
        end
        GLMakie.glLinkProgram(id)
        GLA.islinked(id) ||
            error("Stimuli cannot be drawn by this graphics card: $(GLA.getinfolog(id))")
        types = GLA.uniform_name_type(id)
        return GLA.GLProgram(id, shaders, types, GLA.uniformlocations(types, id))
    end
end

# let the graphics card calculate the image `p`; returns its parameters, which can be changed before
# each frame
function _test_shader!(
    w::TESTWINDOW,
    p::GLMakie.Image,
    dims::Tuple{Real, Real};
    kwargs...,
)::Dict{Symbol, Any}
    GLMakie.gl_switch_context!(GLMakie.to_native(w.screen))
    obj = w.screen.cache[objectid(p)]
    a = obj.vertexarray
    a.program = _test_program(w, a.program, collect(String, keys(a.buffers)))
    u = obj.uniforms
    u[:kind] = Int32(0)
    u[:dims] = GLMakie.Vec2f(dims...)
    u[:mask] = Int32(0)
    u[:mask_sd] = 1.0f0
    u[:opacity] = 1.0f0
    u[:color_mean] = u[:color_amplitude] = GLMakie.Vec3f(0, 0, 0)
    u[:contrast] = 1.0f0
    u[:frequency] = GLMakie.Vec2f(0, 0)
    u[:phase] = 0.0f0
    u[:is_square] = Int32(0)
    u[:element] = 1.0f0
    u[:noise_style] = Int32(0)
    u[:noise_key] = UInt32(0)
    for (k, v) in kwargs
        u[k] = v
    end
    return u
end

# --- dynamic noise ---

# random numbers: pcg3d (Jarzynski and Olano 2020)
function _test_pcg3d(x::UInt32, y::UInt32, z::UInt32)::NTuple{3, UInt32}
    a, b = 0x0019660d, 0x3c6ef35f
    x, y, z = x * a + b, y * a + b, z * a + b
    x += y * z
    y += z * x
    z += x * y
    x, y, z = x ⊻ (x >> 16), y ⊻ (y >> 16), z ⊻ (z >> 16)
    x += y * z
    y += z * x
    z += x * y
    return (x, y, z)
end

# key of the k-th picture (from 0)
_test_noise_key(seed::Int64, k::Int64)::UInt32 =
    _test_pcg3d(seed % UInt32, (seed >> 32) % UInt32, k % UInt32)[1]

# --- random dots ---

mutable struct _TestDots
    const center::GLMakie.Point2f
    const half::NTuple{2, Float64}          # half of the width and height of the field, pixels
    const is_circle::Bool                   # dots beyond the ellipse are not drawn
    const n_signal::Int64                   # number of dots that move in the same direction
    const direction::Float64                # radians
    const step::Float64                     # pixels per refresh
    const lifetime::Int64                   # refreshes; 0: no limit
    const is_random_position::Bool          # noise dots: at a new place in each refresh
    const is_different::Bool                # signal dots: selected again in each refresh
    const xy::Vector{NTuple{2, Float64}}    # from the center, also of the dots that are not drawn
    const angle::Vector{Float64}            # direction of each dot
    const age::Vector{Int64}
    const order::Vector{Int64}              # the first `n_signal` dots are the signal
    rng::Random.Xoshiro
    i::Int64                                # refreshes since the onset
end

_test_dot(d::_TestDots)::NTuple{2, Float64} =
    ((2 * rand(d.rng) - 1) * d.half[1], (2 * rand(d.rng) - 1) * d.half[2])

# new directions of the dots
function _test_dots_direct!(d::_TestDots)::Nothing
    for (k, j) in enumerate(d.order)
        d.angle[j] = k <= d.n_signal ? d.direction : 2 * pi * rand(d.rng)
    end
    return nothing
end

# first picture
function _test_dots_start!(d::_TestDots, seed::Int64)::Nothing
    d.rng = Random.Xoshiro(seed)
    d.i = 0
    # the same dots for the same seed, whatever was shown before
    d.order .= eachindex(d.order)
    Random.shuffle!(d.rng, d.order)
    for j in eachindex(d.xy)
        d.xy[j] = _test_dot(d)
        # they do not disappear all at once
        d.age[j] = d.lifetime > 0 ? rand(d.rng, 0:(d.lifetime - 1)) : 0
    end
    _test_dots_direct!(d)
    return nothing
end

# next refresh
function _test_dots_step!(d::_TestDots)::Nothing
    if d.is_different
        Random.shuffle!(d.rng, d.order)
        _test_dots_direct!(d)
    end
    for (k, j) in enumerate(d.order)
        d.age[j] += 1
        if d.lifetime > 0 && d.age[j] >= d.lifetime
            d.age[j] = 0
            d.xy[j] = _test_dot(d)
            k > d.n_signal && (d.angle[j] = 2 * pi * rand(d.rng))
            continue
        elseif k > d.n_signal && d.is_random_position
            d.xy[j] = _test_dot(d)
            continue
        end
        x, y = d.xy[j] .+ d.step .* (cos(d.angle[j]), sin(d.angle[j]))
        # a dot that leaves the field returns at the opposite side, at another place
        rx, ry = _test_dot(d)
        abs(x) > d.half[1] && ((x, y) = (mod(x + d.half[1], 2 * d.half[1]) - d.half[1], ry))
        abs(y) > d.half[2] && ((x, y) = (rx, mod(y + d.half[2], 2 * d.half[2]) - d.half[2]))
        d.xy[j] = (x, y)
    end
    d.i += 1
    return nothing
end

# positions in the window; NaN: not drawn
function _test_dots_points(d::_TestDots)::Vector{GLMakie.Point2f}
    return map(d.xy) do (x, y)
        d.is_circle && hypot(x / d.half[1], y / d.half[2]) > 1 &&
            return GLMakie.Point2f(NaN)
        return d.center + GLMakie.Point2f(x, y)
    end
end

# --- movies ---

struct _TestMovie
    frames::Vector{Matrix{GLMakie.RGB{GLMakie.N0f8}}}   # x × y (from the bottom)
    fps::Float64
end

# read a movie; all its frames are decoded before the test
# ffmpeg is that of Makie, which uses it to save animations
function _test_movie_load(
    file::String;
    memory::Float64 = Sys.free_memory() / 2,
)::_TestMovie
    F = GLMakie.Makie.FFMPEG_jll
    bad(msg) = throw(ArgumentError("File $file cannot be loaded: $msg."))
    rate = strip(
        _test_read(
            `$(F.ffprobe()) -v error -select_streams v:0 -show_entries stream=avg_frame_rate -of csv=p=0 $file`,
        ),
    )
    m = match(r"^(\d+)/(\d+)", rate)
    (isnothing(m) || "0" in m.captures) && bad("it is not a movie")
    fps = parse(Int64, m[1]) / parse(Int64, m[2])
    # square pixels, a constant frame rate; ppm: the size is given in each frame
    cmd = `$(F.ffmpeg()) -v error -nostdin -i $file -an -sn -vf scale=iw\*sar:ih,setsar=1,vflip -r $(m[1])/$(m[2]) -f image2pipe -c:v ppm -pix_fmt rgb24 -`
    frames = Matrix{GLMakie.RGB{GLMakie.N0f8}}[]
    n_bytes = 0
    err = IOBuffer()
    p = open(pipeline(cmd; stderr = err), "r")
    try
        while !eof(p)
            readline(p) == "P6" || bad("unexpected data")
            nx, ny = parse.(Int64, split(readline(p)))
            readline(p)
            n_bytes += 3 * nx * ny
            n_bytes <= memory || bad(
                "it does not fit in the memory ($nx × $ny pixels, more than $(length(frames)) frames); use a shorter or smaller one",
            )
            push!(frames, read!(p, Matrix{GLMakie.RGB{GLMakie.N0f8}}(undef, nx, ny)))
        end
        wait(p)
    finally
        process_running(p) && kill(p)
        close(p)
    end
    isempty(frames) && bad(strip(String(take!(err))))
    return _TestMovie(frames, fps)
end

# --- stimulus ---

# stimulus on the screen: resolved fields and the plot, created when the window is open
mutable struct _TestStimulus
    fields::Dict{String, Any}
    plot::Union{Nothing, GLMakie.AbstractPlot}
    reversed::Union{Nothing, GLMakie.AbstractPlot}  # pattern reversal: the second picture
    period::Int64                                   # frames of a cycle of flicker or reversal; 0: static
    sound::Union{Nothing, TESTSOUND}
    outline::Vector{GLMakie.Point2f}                # area that can be clicked, pixels from the center
    controls::Vector{TESTCONTROL}                   # "choice", "scale", "input": the control, button
    # changes in time
    rate::Float64                                   # refresh rate, Hz
    seed::Int64                                     # random pictures of this presentation
    uniforms::Dict{Symbol, Any}                     # parameters of the shader; empty: not used
    motion::Union{                                  # pixels, pixels per second, Hz, radians
        Nothing,
        @NamedTuple{
            velocity::NTuple{2, Float64},
            amplitude::NTuple{2, Float64},
            frequency::Float64,
            phase::Float64,
        },
    }
    flicker::Union{Nothing, NTuple{2, Float64}}     # sinusoidal: Hz, phase in radians
    color::GLMakie.RGBAf                            # sinusoidal flicker: at the largest opacity
    drift::Float64                                  # grating: cycles per second
    phase::Float64                                  # grating: at the onset, cycles
    hold::Int64                                     # dynamic noise: frames of a picture; 0: static
    dots::Union{Nothing, _TestDots}
    movie::Union{Nothing, _TestMovie}
    frame::Int64                                    # shown frame of the movie
    texture::Union{Nothing, GLMakie.GLAbstraction.Texture} # picture of the movie in the graphics card
end
_TestStimulus(fields::Dict{String, Any}, plot) = _TestStimulus(
    fields, plot, nothing, 0, nothing, GLMakie.Point2f[], TESTCONTROL[], 60.0, 0,
    Dict{Symbol, Any}(), nothing, nothing, GLMakie.RGBAf(0, 0, 0, 1), 0.0, 0.0, 0,
    nothing, nothing,
    0, nothing,
)

# --- time course ---

# distance from the initial position, in pixels, `i` refreshes since the onset
function _test_offset(s::_TestStimulus, i::Int64)::NTuple{2, Float64}
    m = s.motion
    isnothing(m) && return (0.0, 0.0)
    t = i / s.rate
    return m.velocity .* t .+ m.amplitude .* sin(2 * pi * m.frequency * t + m.phase)
end

# are the pictures random and different in each presentation?
_test_is_random(s::_TestStimulus)::Bool =
    haskey(s.fields, "seed") && isnothing(s.fields["seed"])

_test_is_animated(s::_TestStimulus)::Bool =
    s.period > 0 || s.drift != 0 || s.hold > 0 ||
    !all(isnothing, (s.motion, s.flicker, s.dots, s.movie))

# seeds of the random stimuli for the next presentation
function _test_seed!(stimuli::Vector{_TestStimulus}, seed::Int64)::Nothing
    for (k, s) in enumerate(stimuli)
        _test_is_random(s) && (s.seed = seed + k - 1)
    end
    return nothing
end

# those of the plots that change in time by themselves; new seeds for the next presentation
function _test_animated!(
    w::TESTWINDOW,
    plots::Vector{GLMakie.AbstractPlot},
)::Vector{_TestStimulus}
    out = _TestStimulus[]
    isempty(w.animated) && return out
    for p in plots
        haskey(w.animated, p) || continue
        s, rng = w.animated[p]::Tuple{_TestStimulus, Random.AbstractRNG}
        _test_is_random(s) && (s.seed = Int64(rand(rng, UInt32)))
        # drawn at the same height
        isnothing(s.reversed) ||
            GLMakie.translate!(s.reversed, 0, 0, GLMakie.translation(p)[][3])
        push!(out, s)
    end
    return out
end

# show the picture of the refresh `i` since the onset of the stimuli that change in time
function _test_animate!(stimuli::Vector{_TestStimulus}, i::Int64)::Nothing
    for s in stimuli
        if s.period > 0
            # odd number of frames: visible one frame longer
            on = mod(i, s.period) < cld(s.period, 2)
            s.plot.visible[] == on || (s.plot.visible = on)
            isnothing(s.reversed) ||
                s.reversed.visible[] == !on ||
                (s.reversed.visible = !on)
        end
        if !isnothing(s.motion)
            x, y = _test_offset(s, i)
            for p in (s.plot, s.reversed)
                isnothing(p) || GLMakie.translate!(p, x, y, GLMakie.translation(p)[][3])
            end
        end
        isnothing(s.flicker) || _test_fade!(s, i)
        # drifting grating
        s.drift == 0 ||
            (s.uniforms[:phase] = Float32(mod(s.phase - s.drift * i / s.rate, 1)))
        # dynamic noise
        s.hold == 0 || (s.uniforms[:noise_key] = _test_noise_key(s.seed, fld(i, s.hold)))
        isnothing(s.dots) || _test_animate_dots!(s, s.dots, i)
        isnothing(s.movie) || _test_animate_movie!(s, s.movie, i)
    end
    return nothing
end

# sinusoidal flicker (Chen et al. 2014)
function _test_fade!(s::_TestStimulus, i::Int64)::Nothing
    f, phase = s.flicker
    a = (1 + sin(2 * pi * f * i / s.rate + phase)) / 2
    c = s.color
    if isempty(s.uniforms)
        s.plot.color = GLMakie.RGBAf(c.r, c.g, c.b, c.alpha * a)
    else
        s.uniforms[:opacity] = Float32(c.alpha * a)
    end
    return nothing
end

function _test_animate_dots!(s::_TestStimulus, d::_TestDots, i::Int64)::Nothing
    (i == 0 || i < d.i) && _test_dots_start!(d, s.seed)
    # also the refreshes that were not drawn
    while d.i < i
        _test_dots_step!(d)
    end
    s.plot[1] = _test_dots_points(d)
    return nothing
end

function _test_animate_movie!(s::_TestStimulus, m::_TestMovie, i::Int64)::Nothing
    # tolerance: e.g. 30 frames per second at a measured rate of 60.001 Hz
    k = floor(Int64, i / s.rate * m.fps + 0.01)
    n = length(m.frames)
    # the last frame stays on the screen
    k = 1 + (s.fields["loop"] ? mod(k, n) : min(k, n - 1))
    (i == 0 || k != s.frame) || return nothing
    s.frame = k
    _test_upload!(s.texture, m.frames[k])
    return nothing
end

# send a frame of a movie directly to the graphics card: Makie makes a copy of each picture (8 MB in
# full HD), and the garbage collections that follow drop frames
function _test_upload!(
    t::GLMakie.GLAbstraction.Texture,
    img::Matrix{GLMakie.RGB{GLMakie.N0f8}},
)::Nothing
    size(t) == size(img) ||
        throw(ArgumentError("Size of the frames of the movie has changed."))
    GLMakie.gl_switch_context!(t.context)
    GLMakie.glBindTexture(t.texturetype, t.id)
    # rows are not padded
    GLMakie.glPixelStorei(GLMakie.GL_UNPACK_ALIGNMENT, 1)
    GLMakie.glTexSubImage2D(
        t.texturetype, 0, 0, 0, size(img)..., GLMakie.GL_RGB, GLMakie.GL_UNSIGNED_BYTE, img,
    )
    GLMakie.glBindTexture(t.texturetype, 0)
    return nothing
end
