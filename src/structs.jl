# NeuroAnalyzer structures (NEURO, HEADER, STUDY, DIPOLE, MRI, SURFACE, BEM, SOURCESPACE,
# NOISECOV, FORWARD, SOURCEESTIMATE, INVERSE, NIBSMONTAGE, NIBSCOIL, NIBSPROTOCOL, TESTWINDOW,
# EXPERIMENT), their outer constructors, and the constants and checks used by their inner constructors

# data types of NEURO objects (header.recording[:data_type]), channel types and channel
# units (header.recording[:channel_type], header.recording[:unit])
const _DATA_TYPES = [
    "eeg",
    "ecog",
    "seeg",
    "ieeg",
    "csd",
    "meg",
    "nirs",
    "sensors",
    "eda",
    "mep",
    "avg",
    "tpt",
]
const _CHANNEL_TYPES = [
    "all",
    "eeg",
    "ecog",
    "seeg",
    "ieeg",
    "csd",
    "meg",
    "grad",
    "mag",
    "nirs",
    "nirs_int",
    "nirs_ac",
    "nirs_ph",
    "nirs_od",
    "nirs_dmean",
    "nirs_dvar",
    "nirs_dskew",
    "nirs_mua",
    "nirs_musp",
    "nirs_hbo",
    "nirs_hbr",
    "nirs_hbt",
    "nirs_h2o",
    "nirs_lipid",
    "nirs_bfi",
    "nirs_hrf_dod",
    "nirs_hrf_dmean",
    "nirs_hrf_dvar",
    "nirs_hrf_dskew",
    "nirs_hrf_hbo",
    "nirs_hrf_hbr",
    "nirs_hrf_hbt",
    "nirs_hrf_bfi",
    "nirs_aux",
    "ecg",
    "emg",
    "eog",
    "ref",
    "mrk",
    "sensors",
    "accel",
    "magfld",
    "orient",
    "angvel",
    "mep",
    "eda",
    "other",
]
const _CHANNEL_UNITS = [
    "μV", "mV", "V", "μV/m²", "fT", "fT/cm", "μM/mm", "m/s²", "μT", "°", "μS", "rad/s",
    "",
]

mutable struct HEADER
    subject::Dict
    recording::Dict
    notes::String
end

mutable struct NEURO
    header::NA.HEADER
    history::Vector{String}
    markers::DataFrame
    epochs::DataFrame
    locs::DataFrame
    time_pts::Vector{Float64}
    epoch_time::Vector{Float64}
    data::Array{Float64, 3}
end

# without the epoch metadata (as before v0.26.12): default table (no conditions, onsets of
# consecutive epochs, source = recording file name)
NEURO(
    header::NA.HEADER,
    history::Vector{String},
    markers::DataFrame,
    locs::DataFrame,
    time_pts::Vector{Float64},
    epoch_time::Vector{Float64},
    data::Array{Float64, 3},
) = NEURO(
    header, history, markers,
    _epochs_default(
        size(data, 3), size(data, 2) / header.recording[:sampling_rate];
        source = _epochs_source(header),
    ),
    locs, time_pts, epoch_time, data,
)

# group-level study: recordings (files) described by a design table, measures computed
# for every recording and condition (see study_create())
mutable struct STUDY
    name::String
    notes::String                   # free-text notes
    root::String                    # base folder; relative file names are relative to it
    design::DataFrame               # one row per recording: subject, session, group, file, include, ...
    measures::Dict{Symbol, Any}     # cached measures (:avg, :psd, :tf, :itpc, :erds; :fc and :cor by name), see study_measure!()
    history::Vector{String}
end

# equivalent current dipole, as fitted by dipole_fit()
mutable struct DIPOLE
    pos::Matrix{Float64}            # positions: 1 × 3 (fixed dipole) or time points × 3 (moving dipole)
    q::Matrix{Float64}              # moments: 3 × time points
    gof::Vector{Float64}            # goodness of fit (0–1), one value per fit
    sphere_center::Vector{Float64}  # center of the fitted head sphere
    sphere_radius::Float64          # radius of the fitted head sphere
    frame::Symbol                   # coordinate frame of pos and q (:head: mm, nAm), one of _MRI_FRAMES
    header::Dict{Symbol, Any}       # head model, channels, units, time points
end

# dipole without frame (spherical head model: positions in the units of the channel locations)
DIPOLE(
    pos::Matrix{Float64},
    q::Matrix{Float64},
    gof::Vector{Float64},
    sphere_center::Vector{Float64},
    sphere_radius::Float64,
) = DIPOLE(pos, q, gof, sphere_center, sphere_radius, :unknown, Dict{Symbol, Any}())

# single dipole with position `pos` and moment `q` in a unit sphere (no fit)
DIPOLE(pos::NTuple{3, Real}, q::NTuple{3, Real}) = DIPOLE(
    reshape(Float64[pos...], 1, 3), reshape(Float64[q...], 3, 1), Float64[], zeros(3),
    1.0,
)

# coordinate frames of MRI volumes and surfaces: scanner RAS, FreeSurfer surface RAS
# (tkregister), MNI space, EEG/MEG head frame, unknown
const _MRI_FRAMES = (:ras, :tkr, :mni, :head, :unknown)

# 4×4 affine transform: real, finite, last row [0 0 0 1]
function _check_affine(a::AbstractMatrix)::Nothing
    size(a) == (4, 4) || throw(ArgumentError("affine must be a 4×4 matrix."))
    all(isfinite, a) || throw(ArgumentError("affine must be finite."))
    a[4, :] == [0, 0, 0, 1] ||
        throw(ArgumentError("The last row of affine must be [0 0 0 1]."))
    return nothing
end

# MRI volume(s): voxel data in the orientation of the file (not resampled); the affine
# maps 0-based voxel indices (i, j, k) to coordinates in mm in `frame`, as in NIfTI and
# MGH files: [x, y, z, 1] = affine * [i, j, k, 1]; Julia index data[i + 1, j + 1, k + 1, v]
mutable struct MRI
    data::Array{Float32, 4}         # voxels: x × y × z × volumes (1 volume for anatomical images)
    affine::Matrix{Float64}         # 4×4: 0-based voxel indices → mm in `frame`
    frame::Symbol                   # coordinate frame, one of _MRI_FRAMES
    header::Dict{Symbol, Any}       # file name, modality, original header fields
    history::Vector{String}
    function MRI(
        data::Array{Float32, 4},
        affine::Matrix{Float64},
        frame::Symbol,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        # validate
        all(>(0), size(data)) || throw(ArgumentError("data must not be empty."))
        _check_affine(affine)
        abs(LinearAlgebra.det(affine[1:3, 1:3])) > 0 ||
            throw(ArgumentError("affine must be invertible."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        return new(data, affine, frame, header, history)
    end
end

# volume(s) with an affine (default: 1 mm isotropic voxels, origin at the first voxel);
# 3D data are one volume
MRI(
    data::AbstractArray{<:Real, 4};
    affine::AbstractMatrix{<:Real} = Matrix{Float64}(LinearAlgebra.I, 4, 4),
    frame::Symbol = :unknown,
    header::Dict{Symbol, Any} = Dict{Symbol, Any}(),
) = MRI(Array{Float32, 4}(data), Matrix{Float64}(affine), frame, header, String[])
MRI(data::AbstractArray{<:Real, 3}; kwargs...) =
    MRI(reshape(data, size(data)..., 1); kwargs...)

# triangulated surface: vertex coordinates in mm in `frame` and triangles (1-based
# vertex indices, counter-clockwise seen from outside: normals point outwards); values
# defined at the vertices (e.g. curvature, thickness, source estimates, electric field)
mutable struct SURFACE
    vertices::Matrix{Float64}       # vertices × 3 (x, y, z)
    faces::Matrix{Int64}            # triangles × 3 (vertex indices)
    values::Dict{Symbol, Matrix{Float64}}  # per-vertex data: vertices × components (e.g. :magnE n × 1, :E n × 3)
    frame::Symbol                   # coordinate frame, one of _MRI_FRAMES
    header::Dict{Symbol, Any}       # file name, surface type (e.g. pial, scalp), original fields
    history::Vector{String}
    function SURFACE(
        vertices::Matrix{Float64},
        faces::Matrix{Int64},
        values::Dict{Symbol, Matrix{Float64}},
        frame::Symbol,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        # validate
        size(vertices, 2) == 3 || throw(ArgumentError("vertices must have 3 columns."))
        size(faces, 2) == 3 || throw(ArgumentError("faces must have 3 columns."))
        all(isfinite, vertices) || throw(ArgumentError("vertices must be finite."))
        all(f -> 1 <= f <= size(vertices, 1), faces) ||
            throw(ArgumentError("faces must be in [1, $(size(vertices, 1))]."))
        for (k, v) in values
            size(v, 1) == size(vertices, 1) && size(v, 2) >= 1 || throw(
                ArgumentError(
                    "values[:$k] must have $(size(vertices, 1)) rows (one per vertex) and ≥ 1 column.",
                ),
            )
        end
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        return new(vertices, faces, values, frame, header, history)
    end
end

# surface with optional per-vertex values (a vector is one component: n × 1)
SURFACE(
    vertices::AbstractMatrix{<:Real},
    faces::AbstractMatrix{<:Integer};
    values::AbstractDict{Symbol} = Dict{Symbol, Matrix{Float64}}(),
    frame::Symbol = :unknown,
    header::Dict{Symbol, Any} = Dict{Symbol, Any}(),
) = SURFACE(
    Matrix{Float64}(vertices),
    Matrix{Int64}(faces),
    Dict{Symbol, Matrix{Float64}}(
        k => Matrix{Float64}(v isa AbstractVector ? reshape(v, :, 1) : v) for
        (k, v) in values
    ),
    frame,
    header,
    String[],
)

# closed and consistently oriented triangle mesh: each directed edge is used by exactly one
# triangle and its reverse by exactly one other triangle
function _check_closed(srf::SURFACE, name::String)::Nothing
    e = Dict{Tuple{Int64, Int64}, Int64}()
    for f in eachrow(srf.faces)
        for (a, b) in ((f[1], f[2]), (f[2], f[3]), (f[3], f[1]))
            e[(a, b)] = get(e, (a, b), 0) + 1
        end
    end
    all(n -> n == 1, values(e)) && all(k -> get(e, (k[2], k[1]), 0) == 1, keys(e)) ||
        throw(ArgumentError("$name must be a closed, consistently oriented triangle mesh."))
    return nothing
end

# boundary element model (BEM): nested closed surfaces separating compartments of
# constant conductivity, innermost first (1 layer: inner skull; 3 layers: inner skull,
# outer skull, scalp); conductivity[i] is the conductivity of the compartment inside
# surfaces[i] (and outside surfaces[i - 1]), outside the outermost surface is air (0);
# solution: BEM solution matrix (potentials at the collocation points of all surfaces,
# innermost first, from the infinite-medium potentials of the sources; dimensionless);
# 0 × 0: model only, not solved
const _BEM_METHODS = (:linear, :constant)
mutable struct BEM
    surfaces::Vector{SURFACE}       # innermost first, same frame
    conductivity::Vector{Float64}   # S/m, one per surface (compartment inside it)
    solution::Matrix{Float64}       # nsol × nsol or 0 × 0 (not solved)
    method::Symbol                  # collocation: :linear (at vertices), :constant (at triangles)
    frame::Symbol                   # coordinate frame of the surfaces, one of _MRI_FRAMES
    header::Dict{Symbol, Any}       # file name, solver, original fields
    history::Vector{String}
    function BEM(
        surfaces::Vector{SURFACE},
        conductivity::Vector{Float64},
        solution::Matrix{Float64},
        method::Symbol,
        frame::Symbol,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        # validate
        isempty(surfaces) && throw(ArgumentError("surfaces must not be empty."))
        length(conductivity) == length(surfaces) ||
            throw(
                ArgumentError(
                    "conductivity must have $(length(surfaces)) values (one per surface).",
                ),
            )
        all(c -> isfinite(c) && c > 0, conductivity) ||
            throw(ArgumentError("conductivity must be > 0."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        all(s -> s.frame === frame, surfaces) ||
            throw(
                ArgumentError("all surfaces must be in the frame of the model (:$frame)."),
            )
        for (i, s) in enumerate(surfaces)
            _check_closed(s, "surfaces[$i]")
        end
        # normals outwards and nesting (necessary condition): enclosed volumes > 0, increasing
        vol = [_mesh_signed_volume(s.vertices, s.faces) for s in surfaces]
        all(>(0), vol) ||
            throw(
                ArgumentError(
                    "surfaces must be oriented with the normals pointing outwards.",
                ),
            )
        issorted(vol; lt = <=) ||
            throw(
                ArgumentError(
                    "surfaces must be ordered innermost first (increasing enclosed volume).",
                ),
            )
        method in _BEM_METHODS ||
            throw(ArgumentError("method must be one of $(_BEM_METHODS)."))
        if !isempty(solution)
            nsol = sum(
                s -> method === :linear ? size(s.vertices, 1) : size(s.faces, 1),
                surfaces,
            )
            size(solution) == (nsol, nsol) ||
                throw(
                    ArgumentError("solution must be $nsol × $nsol for method = :$method."),
                )
            all(isfinite, solution) || throw(ArgumentError("solution must be finite."))
        end
        return new(surfaces, conductivity, solution, method, frame, header, history)
    end
end

# model (not solved) or solved model; the frame is taken from the surfaces
BEM(
    surfaces::AbstractVector{SURFACE},
    conductivity::AbstractVector{<:Real};
    solution::AbstractMatrix{<:Real} = zeros(0, 0),
    method::Symbol = :linear,
    header::Dict{Symbol, Any} = Dict{Symbol, Any}(),
) = BEM(
    Vector{SURFACE}(surfaces),
    Vector{Float64}(conductivity),
    Matrix{Float64}(solution),
    method,
    isempty(surfaces) ? :unknown : first(surfaces).frame,
    header,
    String[],
)

# source space: candidate source (dipole) locations in use, of one or more spaces (e.g. the
# two cortical surfaces, a volume grid inside the inner skull, discrete points), concatenated
# in the order of the spaces; the columns of a forward solution follow this order
const _SRC_KINDS = (:surface, :volume, :discrete)
mutable struct SOURCESPACE
    pos::Matrix{Float64}            # sources × 3 (x, y, z), mm
    normals::Matrix{Float64}        # sources × 3, unit vectors (surface: normal to the cortex)
    space::Vector{Int64}            # space of each source (index into `spaces`)
    vertices::Vector{Int64}         # index of each source in the full surface/grid of its space
    spaces::Vector{Symbol}          # name of each space, e.g. :lh, :rh, :volume
    kind::Vector{Symbol}            # kind of each space, one of _SRC_KINDS
    triangles::Vector{Matrix{Int64}}  # per space: triangles between its sources (1-based indices into the sources of that space); 0 × 3 if none
    frame::Symbol                   # coordinate frame, one of _MRI_FRAMES
    header::Dict{Symbol, Any}       # file name, per-space information (e.g. volume grid)
    history::Vector{String}
    function SOURCESPACE(
        pos::Matrix{Float64},
        normals::Matrix{Float64},
        space::Vector{Int64},
        vertices::Vector{Int64},
        spaces::Vector{Symbol},
        kind::Vector{Symbol},
        triangles::Vector{Matrix{Int64}},
        frame::Symbol,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        n = size(pos, 1)
        n > 0 || throw(ArgumentError("pos must not be empty."))
        size(pos, 2) == 3 || throw(ArgumentError("pos must have 3 columns."))
        size(normals) == size(pos) ||
            throw(ArgumentError("normals must have the size of pos."))
        all(isfinite, pos) && all(isfinite, normals) ||
            throw(ArgumentError("pos and normals must be finite."))
        length(space) == n && length(vertices) == n ||
            throw(ArgumentError("space and vertices must have one value per source."))
        ns = length(spaces)
        length(kind) == ns && length(triangles) == ns ||
            throw(ArgumentError("kind and triangles must have one value per space."))
        all(in(_SRC_KINDS), kind) ||
            throw(ArgumentError("kind must be one of $(_SRC_KINDS)."))
        all(s -> 1 <= s <= ns, space) || throw(ArgumentError("space must be in [1, $ns]."))
        issorted(space) || throw(ArgumentError("sources must be ordered by space."))
        for i = 1:ns
            ni = count(==(i), space)
            ni > 0 || throw(ArgumentError("space $(spaces[i]) has no sources."))
            t = triangles[i]
            size(t, 2) == 3 || throw(ArgumentError("triangles[$i] must have 3 columns."))
            all(x -> 1 <= x <= ni, t) ||
                throw(
                    ArgumentError(
                        "triangles[$i] must be in [1, $ni] (sources of space $(spaces[i])).",
                    ),
                )
        end
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        return new(
            pos,
            normals,
            space,
            vertices,
            spaces,
            kind,
            triangles,
            frame,
            header,
            history,
        )
    end
end

# noise covariance (channels × channels) for source localization, in the units of the
# channels (μV², fT², (fT/cm)²); nfree: degrees of freedom (number of samples - 1)
mutable struct NOISECOV
    cov::Matrix{Float64}            # channels × channels, symmetric
    labels::Vector{String}          # channels
    channel_type::Vector{String}    # channel types
    units::Vector{String}           # units of the channels
    nfree::Int64                    # degrees of freedom
    method::Symbol                  # :empirical, :ledoit_wolf, :imported, :unknown
    shrinkage::Float64              # Ledoit-Wolf shrinkage (0: none)
    reg::Float64                    # regularization (fraction of the mean variance per channel type)
    header::Dict{Symbol, Any}
    history::Vector{String}
    function NOISECOV(
        cov::Matrix{Float64},
        labels::Vector{String},
        channel_type::Vector{String},
        units::Vector{String},
        nfree::Int64,
        method::Symbol,
        shrinkage::Float64,
        reg::Float64,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        n = length(labels)
        n > 0 || throw(ArgumentError("labels must not be empty."))
        size(cov) == (n, n) ||
            throw(ArgumentError("cov must be $n × $n (one row and column per channel)."))
        length(channel_type) == n && length(units) == n ||
            throw(ArgumentError("channel_type and units must have one value per channel."))
        allunique(labels) || throw(ArgumentError("labels must be unique."))
        all(isfinite, cov) || throw(ArgumentError("cov must be finite."))
        isapprox(cov, cov'; rtol = 1e-8, atol = 1e-12 * maximum(abs, cov; init = 0.0)) ||
            throw(ArgumentError("cov must be symmetric."))
        nfree >= 0 || throw(ArgumentError("nfree must be ≥ 0."))
        0 <= shrinkage <= 1 || throw(ArgumentError("shrinkage must be in [0, 1]."))
        reg >= 0 || throw(ArgumentError("reg must be ≥ 0."))
        return new(
            cov,
            labels,
            channel_type,
            units,
            nfree,
            method,
            shrinkage,
            reg,
            header,
            history,
        )
    end
end

# covariance of channels with known types (e.g. a diagonal model of the sensor noise)
NOISECOV(
    cov::AbstractMatrix{<:Real},
    labels::AbstractVector{<:AbstractString},
    channel_type::AbstractVector{<:AbstractString};
    units::AbstractVector{<:AbstractString} = [
        get(Dict("eeg" => "μV", "mag" => "fT", "grad" => "fT/cm"), t, "") for
        t in channel_type
    ],
    nfree::Integer = 0,
    method::Symbol = :unknown,
) = NOISECOV(
    Matrix{Float64}(cov),
    String.(labels),
    String.(channel_type),
    String.(units),
    Int64(nfree),
    method,
    0.0,
    0.0,
    Dict{Symbol, Any}(),
    String[],
)

# forward solution (lead field): signal at each channel produced by a unit dipole at each
# source; free orientation: 3 columns per source (dipole along x, y, z of `frame`), fixed
# orientation: 1 column per source (dipole along the normal of the source space); units: SI
# per A·m (EEG: V, magnetometers and axial gradiometers: T, planar gradiometers: T/m), see
# header[:units]
const _FWD_ORIENTATIONS = (:free, :fixed)
mutable struct FORWARD
    gain::Matrix{Float64}           # channels × (3 × sources) or channels × sources
    labels::Vector{String}          # channel labels (rows of gain)
    channel_type::Vector{String}    # channel types: "eeg", "mag", "grad"
    src::SOURCESPACE                # sources (columns of gain), in `frame`
    orientation::Symbol             # :free or :fixed
    frame::Symbol                   # coordinate frame of the sources and dipole orientations
    header::Dict{Symbol, Any}       # file name, units, transforms (mm), bad channels
    history::Vector{String}
    function FORWARD(
        gain::Matrix{Float64},
        labels::Vector{String},
        channel_type::Vector{String},
        src::SOURCESPACE,
        orientation::Symbol,
        frame::Symbol,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        nch = size(gain, 1)
        nch > 0 || throw(ArgumentError("gain must not be empty."))
        length(labels) == nch && length(channel_type) == nch ||
            throw(
                ArgumentError(
                    "labels and channel_type must have one value per row of gain.",
                ),
            )
        orientation in _FWD_ORIENTATIONS ||
            throw(ArgumentError("orientation must be one of $(_FWD_ORIENTATIONS)."))
        ncol = (orientation === :free ? 3 : 1) * size(src.pos, 1)
        size(gain, 2) == ncol ||
            throw(
                ArgumentError(
                    "gain must have $ncol columns ($(orientation) orientation, $(size(src.pos, 1)) sources).",
                ),
            )
        all(isfinite, gain) || throw(ArgumentError("gain must be finite."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        src.frame === frame ||
            throw(
                ArgumentError(
                    "src must be in the frame of the forward solution (:$frame).",
                ),
            )
        return new(gain, labels, channel_type, src, orientation, frame, header, history)
    end
end

# source estimate: activity of each source of a source space over time, the output of the
# inverse methods (as SourceEstimate and VectorSourceEstimate of MNE-Python); scalar: 1
# component per source (e.g. current along the normal, amplitude, dSPM, power), vector: 3
# components per source (along x, y, z of the frame of the source space)
const _STC_MEASURES = (:current, :amplitude, :dspm, :sloreta, :eloreta, :power, :unknown)
mutable struct SOURCEESTIMATE
    data::Array{Float64, 3}         # sources × components (1 or 3) × time points
    src::SOURCESPACE                # sources (rows of data), in their frame
    time::Vector{Float64}           # time points (s), e.g. epoch time (0: stimulus)
    measure::Symbol                 # what the values are, one of _STC_MEASURES
    units::String                   # units of the values, e.g. "nAm"; "" for unitless measures (dSPM, sLORETA)
    header::Dict{Symbol, Any}       # inverse method, regularization, channels, file name, subject
    history::Vector{String}
    function SOURCEESTIMATE(
        data::Array{Float64, 3},
        src::SOURCESPACE,
        time::Vector{Float64},
        measure::Symbol,
        units::String,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        n = size(src.pos, 1)
        size(data, 1) == n ||
            throw(ArgumentError("data must have one row per source ($n sources)."))
        size(data, 2) in (1, 3) ||
            throw(
                ArgumentError(
                    "data must have 1 (scalar) or 3 (vector) components per source.",
                ),
            )
        size(data, 3) == length(time) ||
            throw(
                ArgumentError(
                    "data must have one column per time point ($(length(time)) time points).",
                ),
            )
        isempty(time) && throw(ArgumentError("time must not be empty."))
        all(isfinite, time) || throw(ArgumentError("time must be finite."))
        (length(time) == 1 || all(>(0), diff(time))) ||
            throw(ArgumentError("time must be strictly increasing."))
        all(isfinite, data) || throw(ArgumentError("data must be finite."))
        measure in _STC_MEASURES ||
            throw(ArgumentError("measure must be one of $(_STC_MEASURES)."))
        return new(data, src, time, measure, units, header, history)
    end
end

# source estimate from a matrix (sources × time points: scalar) or an array (sources × 3 ×
# time points: vector)
SOURCEESTIMATE(
    data::AbstractArray{<:Real},
    src::SOURCESPACE,
    time::AbstractVector{<:Real};
    measure::Symbol = :unknown,
    units::AbstractString = "",
) = SOURCEESTIMATE(
    ndims(data) == 2 ? reshape(Array{Float64}(data), size(data, 1), 1, size(data, 2)) :
    ndims(data) == 3 ? Array{Float64, 3}(data) :
    throw(
        ArgumentError("data must be sources × time points or sources × 3 × time points."),
    ),
    src,
    Vector{Float64}(time),
    measure,
    String(units),
    Dict{Symbol, Any}(),
    String[],
)

# inverse operator of the minimum-norm methods (MNE, dSPM, sLORETA), as InverseOperator of
# MNE-Python: the parts that do not depend on the data. The kernel of the minimum-norm estimate
# is K = R^(1/2) V diag(s / (s² + λ)) Uᵀ W, with the whitener W (components × channels, in the
# units of NeuroAnalyzer signals: μV, fT, fT/cm; projectors included), the SVD of the whitened
# and weighted lead field W G R^(1/2) = U diag(s) Vᵀ and the source covariance R (diagonal);
# the estimate is in A·m (number of averages 1, see apply_inverse())
mutable struct INVERSE
    labels::Vector{String}          # channels (columns of whitener)
    channel_type::Vector{String}    # channel types: "eeg", "mag", "grad"
    src::SOURCESPACE                # sources, in `frame`
    orientation::Symbol             # :fixed (1 column per source) or :free (3 columns per source)
    loose::Float64                  # weight of the tangential components: 0 (fixed), 0–1 (loose), 1 (free)
    depth::Float64                  # exponent of the depth weighting (0: none; NaN: unknown, imported)
    source_nn::Matrix{Float64}      # columns × 3: orientation of each column (in `frame`)
    source_cov::Vector{Float64}     # columns: source covariance R (depth, orientation prior, scaling)
    whitener::Matrix{Float64}       # components × channels: W (projectors included)
    eigen_fields::Matrix{Float64}   # k × components: Uᵀ
    sing::Vector{Float64}           # k: singular values s
    eigen_leads::Matrix{Float64}    # columns × k: V
    noise_cov::NOISECOV             # noise covariance of the channels
    frame::Symbol                   # coordinate frame of the sources and orientations
    header::Dict{Symbol, Any}       # file name, priors, projectors, transforms, rank
    history::Vector{String}
    function INVERSE(
        labels::Vector{String},
        channel_type::Vector{String},
        src::SOURCESPACE,
        orientation::Symbol,
        loose::Float64,
        depth::Float64,
        source_nn::Matrix{Float64},
        source_cov::Vector{Float64},
        whitener::Matrix{Float64},
        eigen_fields::Matrix{Float64},
        sing::Vector{Float64},
        eigen_leads::Matrix{Float64},
        noise_cov::NOISECOV,
        frame::Symbol,
        header::Dict{Symbol, Any},
        history::Vector{String},
    )
        nch = length(labels)
        nch > 0 || throw(ArgumentError("labels must not be empty."))
        length(channel_type) == nch ||
            throw(ArgumentError("channel_type must have one value per channel."))
        orientation in _FWD_ORIENTATIONS ||
            throw(ArgumentError("orientation must be one of $(_FWD_ORIENTATIONS)."))
        ncol = (orientation === :free ? 3 : 1) * size(src.pos, 1)
        size(source_nn) == (ncol, 3) || throw(ArgumentError("source_nn must be $ncol × 3."))
        length(source_cov) == ncol ||
            throw(ArgumentError("source_cov must have $ncol values."))
        size(whitener, 2) == nch ||
            throw(ArgumentError("whitener must have one column per channel."))
        k = length(sing)
        size(eigen_fields) == (k, size(whitener, 1)) ||
            throw(ArgumentError("eigen_fields must be $k × $(size(whitener, 1))."))
        size(eigen_leads) == (ncol, k) ||
            throw(ArgumentError("eigen_leads must be $ncol × $k."))
        0 <= loose <= 1 || throw(ArgumentError("loose must be in [0, 1]."))
        orientation === :fixed && loose != 0 &&
            throw(ArgumentError("loose must be 0 for a fixed orientation."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        src.frame === frame || throw(
            ArgumentError("src must be in the frame of the inverse operator (:$frame)."),
        )
        return new(
            labels, channel_type, src, orientation, loose, depth, source_nn, source_cov,
            whitener, eigen_fields, sing, eigen_leads, noise_cov, frame, header, history,
        )
    end
end

# non-invasive brain stimulation (NIBS): columns of the montage elements
const _NIBS_POS_COLS = [:label, :x, :y, :z, :ydir, :ydir_x, :ydir_y, :ydir_z]
const _NIBS_TES_COLS =
    [_NIBS_POS_COLS; [:channel, :current, :shape, :width, :height, :thickness]]
const _NIBS_TMS_COLS = [_NIBS_POS_COLS; [:coil, :distance, :didt, :intensity]]
const _NIBS_SHAPES = (:rect, :ellipse, :custom)
const _NIBS_TES_TYPES = (:tDCS, :tACS, :tRNS, :tPCS)
const _NIBS_TMS_TYPES = (:TMS, :rTMS, :iTBS, :cTBS)

# montage of non-invasive brain stimulation: TES electrodes or TMS coil positions with their
# currents or intensities (all a simulation of the field needs); a position is a label of
# the EEG cap `cap` (columns :label, :ydir) or coordinates in mm in `frame` (:x, :y, :z,
# :ydir_x, :ydir_y, :ydir_z; NaN: position from the label)
mutable struct NIBSMONTAGE
    type::Symbol                    # :tes (electrodes) or :tms (coil positions)
    elements::DataFrame             # one row per electrode or coil position, see _NIBS_TES_COLS, _NIBS_TMS_COLS
    cap::String                     # EEG cap of the position labels (e.g. SimNIBS EEG10-10_UI_Jurak_2007)
    frame::Symbol                   # coordinate frame of the coordinates, one of _MRI_FRAMES
    header::Dict{Symbol, Any}       # name, source (e.g. SimNIBS), notes
    function NIBSMONTAGE(
        type::Symbol,
        elements::DataFrame,
        cap::String,
        frame::Symbol,
        header::Dict{Symbol, Any},
    )
        # validate
        type in (:tes, :tms) || throw(ArgumentError("type must be :tes or :tms."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        cols = type === :tes ? _NIBS_TES_COLS : _NIBS_TMS_COLS
        miss = setdiff(cols, Symbol.(names(elements)))
        isempty(miss) || throw(
            ArgumentError(
                "elements must have the columns $(join(":" .* string.(miss), ", ")).",
            ),
        )
        n = DataFrames.nrow(elements)
        n >= (type === :tes ? 2 : 1) ||
            throw(
                ArgumentError(
                    type === :tes ? "A TES montage must have ≥ 2 electrodes." :
                    "A TMS montage must have ≥ 1 coil position.",
                ),
            )
        for (i, r) in enumerate(eachrow(elements))
            !isempty(r.label) || all(isfinite, (r.x, r.y, r.z)) ||
                throw(
                    ArgumentError("Element $i must have a label or coordinates (x, y, z)."),
                )
        end
        if type === :tes
            all(s -> s in _NIBS_SHAPES, elements.shape) ||
                throw(
                    ArgumentError(
                        "shape must be one of $(join(":" .* string.(_NIBS_SHAPES), ", ")).",
                    ),
                )
            # custom shapes (e.g. imported): size may be unknown (NaN)
            all(
                r ->
                    r.width > 0 && r.height > 0 ||
                    r.shape === :custom && isnan(r.width) && isnan(r.height),
                eachrow(elements),
            ) || throw(ArgumentError("width and height must be > 0 mm."))
            all(t -> !isempty(t) && all(>(0), t), elements.thickness) ||
                throw(ArgumentError("thickness must be ≥ 1 value > 0 mm per electrode."))
            all(isfinite, elements.current) ||
                throw(ArgumentError("current must be finite."))
            # one current per channel; the currents of the channels sum to 0
            ch = unique(elements.channel)
            all(>=(1), ch) || throw(ArgumentError("channel must be ≥ 1."))
            i_ch = [unique(elements.current[elements.channel .== c]) for c in ch]
            all(==(1) ∘ length, i_ch) ||
                throw(
                    ArgumentError(
                        "Electrodes of the same channel must have the same current.",
                    ),
                )
            abs(sum(first.(i_ch))) <= 1e-9 * max(1.0, maximum(abs, elements.current)) ||
                throw(
                    ArgumentError(
                        "The currents of the channels must sum to 0 mA (sum: $(sum(first.(i_ch))) mA).",
                    ),
                )
        else
            all(>=(0), elements.distance) ||
                throw(ArgumentError("distance must be ≥ 0 mm."))
            all(d -> isnan(d) || d > 0, elements.didt) ||
                throw(ArgumentError("didt must be > 0 A/µs."))
            all(i -> isnan(i) || 0 < i <= 100, elements.intensity) ||
                throw(ArgumentError("intensity must be in (0, 100] % MSO."))
        end
        return new(type, elements, cap, frame, header)
    end
end

# TMS coil: geometry as magnetic dipoles in the coil frame (origin: center of the windings, z axis
# away from the head, y axis along the handle) and its parameters
mutable struct NIBSCOIL
    name::String                    # name of the coil
    type::Symbol                    # :fig8 (built-in geometry)
    pos::Matrix{Float64}            # dipole positions in m (coil frame), dipoles × 3
    mom::Matrix{Float64}            # dipole moments per ampere of the coil current (A·m²/A), dipoles × 3
    didt_max::Float64               # dI/dt at 100% of the stimulator output (A/µs), NaN: unknown
    header::Dict{Symbol, Any}       # geometry (e.g. :r_in, :r_out in mm, :turns), source
    function NIBSCOIL(
        name::String,
        type::Symbol,
        pos::Matrix{Float64},
        mom::Matrix{Float64},
        didt_max::Float64,
        header::Dict{Symbol, Any},
    )
        # validate
        type in (:fig8,) || throw(ArgumentError("type must be :fig8."))
        size(pos, 2) == 3 && size(mom, 2) == 3 ||
            throw(ArgumentError("pos and mom must have 3 columns (x, y, z)."))
        size(pos, 1) == size(mom, 1) >= 1 ||
            throw(ArgumentError("pos and mom must have the same number of dipoles (≥ 1)."))
        all(isfinite, pos) && all(isfinite, mom) ||
            throw(ArgumentError("pos and mom must be finite."))
        isnan(didt_max) || didt_max > 0 ||
            throw(ArgumentError("didt_max must be > 0 A/µs."))
        return new(name, type, pos, mom, didt_max, header)
    end
end

# protocol of non-invasive brain stimulation: montage, waveform or pulse sequence, timing
mutable struct NIBSPROTOCOL
    type::Symbol                    # TES: :tDCS, :tACS, :tRNS, :tPCS; TMS: :TMS, :rTMS, :iTBS, :cTBS
    montage::NIBSMONTAGE            # electrodes (currents) or coil positions (intensities)
    waveform::Dict{Symbol, Any}     # parameters of the waveform (TES) or the pulse sequence (TMS), see nibs_protocol()
    duration::Float64               # duration of one session (s; TES: including the ramps)
    ramp_in::Float64                # s (TES)
    ramp_out::Float64               # s (TES)
    sham::Bool                      # sham stimulation (TES: ramps only)
    sessions::Int64                 # number of sessions
    header::Dict{Symbol, Any}       # name, notes
    function NIBSPROTOCOL(
        type::Symbol,
        montage::NIBSMONTAGE,
        waveform::Dict{Symbol, Any},
        duration::Float64,
        ramp_in::Float64,
        ramp_out::Float64,
        sham::Bool,
        sessions::Int64,
        header::Dict{Symbol, Any},
    )
        # validate
        type in (_NIBS_TES_TYPES..., _NIBS_TMS_TYPES...) || throw(
            ArgumentError(
                "type must be one of $(join(":" .* string.((_NIBS_TES_TYPES..., _NIBS_TMS_TYPES...)), ", ")).",
            ),
        )
        mt = type in _NIBS_TES_TYPES ? :tes : :tms
        montage.type === mt ||
            throw(ArgumentError("A $type protocol requires a :$mt montage."))
        mt === :tes && duration <= 0 && throw(ArgumentError("duration must be > 0 s."))
        duration >= 0 || throw(ArgumentError("duration must be ≥ 0 s."))
        ramp_in >= 0 && ramp_out >= 0 ||
            throw(ArgumentError("ramp_in and ramp_out must be ≥ 0 s."))
        ramp_in + ramp_out <= duration ||
            throw(ArgumentError("ramp_in + ramp_out must be ≤ duration ($duration s)."))
        sessions >= 1 || throw(ArgumentError("sessions must be ≥ 1."))
        return new(
            type,
            montage,
            waveform,
            duration,
            ramp_in,
            ramp_out,
            sham,
            sessions,
            header,
        )
    end
end

"""
Window presenting the stimuli of a test (`test_window()`), with the log of the presentation.
All times are in seconds from the opening of the window.
"""
mutable struct TESTWINDOW
    screen::Union{Nothing, GLMakie.Screen} # window (nothing: closed)
    scene::GLMakie.Scene            # stimuli are drawn here; pixels, origin at the center
    refresh_rate::Float64           # measured refresh rate in Hz
    sync::Symbol                    # source of the flip times: :oml, :present, :swap or :timer
    t0::UInt64                      # opening of the window (time_ns())
    flips::Vector{Float64}          # time of each flip
    dropped::Vector{Int64}          # refreshes missed before each flip
    events::DataFrame               # presented stimuli: block, trial, label, onset, duration, frames, dropped
    keys::DataFrame                 # pressed keys and mouse buttons: key, time
    clicks::DataFrame               # mouse clicks: button, x, y, time, control
    sounds::DataFrame               # played sounds: block, trial, label, onset, duration, left, right
    trials::DataFrame               # trials and responses (test_run())
    block::String                   # current block and trial, written to events
    trial::Int64
    pending::Int64                  # event still on the screen (row of events; 0: none)
    aborted::Bool                   # ESC pressed or window closed by the user
    file_name::String               # log file (empty: not saved)
    header::Dict{Symbol, Any}       # monitor, resolution, date, platform
    input::Union{Nothing, Function} # reads another input device, e.g. a button (nothing: keyboard only)
    audio::Any                      # audio output, opened by the first sound (nothing: not used)
    shown::Vector{GLMakie.AbstractPlot} # stimuli of the last presentation, visible until the next flip
    log::Any                        # files to which the log is saved during the test (nothing: not saved)
    held::Vector{Tuple{String, Int64, Int64}} # keys that are held down: key, row of keys, row of trials (0: none)
    typed::Union{Nothing, Vector{Tuple{Char, Float64}}} # typed characters and their times (nothing: no text field is shown)
    animated::IdDict{Any, Any}      # plots of test_stimulus!() that change in time and their parameters
    marked::Any                     # rows of the log written as markers to the running recordings (nothing: warm-up)
end

"""
Sound of a test (`test_sound!()`), ready to be played with `test_play!()` or `test_show!()`.
"""
struct TESTSOUND
    label::String               # name in the log
    data::Matrix{Float32}       # samples, left and right channel × time, -1 to 1
    rate::Float64               # sampling rate in Hz
    fields::Dict{String, Any}   # parameters
end

"""
Control of a test (`test_button!()`, `test_choice!()`, `test_scale!()`, `test_input!()`), shown with
`test_controls!()`.
"""
mutable struct TESTCONTROL
    type::Symbol                            # :button, :choice, :scale or :input
    label::String                           # name in the log
    options::Vector{String}                 # texts of the boxes (one for a button), labels of a scale
    boxes::Vector{GLMakie.Rect2f}           # positions of the boxes, pixels from the center
    plots::Vector{GLMakie.AbstractPlot}     # a box and its text for each option; scale: line, marker, labels
    selected::Int64                         # selected option (0: button); text field: 1: receives the typed text
    enabled::Bool                           # reacts to the mouse
    hovered::Int64                          # box under the cursor (0: none)
    f::Function                             # called after a click
    value::Float64                          # value of a scale (NaN: none)
    range::NTuple{3, Float64}               # scale: lowest and highest value, step (0: continuous)
    text::String                            # text of a text field
    max_length::Int64                       # its largest number of characters
end

"""
Recording of a signal in real time (`recorder()`). All times are in seconds from the start of the
recording.
"""
mutable struct RECORDER
    fs::Int64                       # sampling rate in Hz
    label::Vector{String}           # channels: labels, types, units
    type::Vector{String}
    unit::Vector{String}
    data_type::String               # data type of the NEURO object
    source::Function                # returns new samples (channels × samples) or nothing
    prepare::Function               # called before the recording
    close::Function                 # called after the recording
    beep::Bool                      # sound at the start and at the end
    n_max::Int64                    # samples to record (0: until stopped)
    file_name::String               # file of the NEURO object (empty: not saved)
    file_raw::String                # file written during the recording (.rec)
    date::String                    # start of the recording
    t0::UInt64                      # start of the recording (time_ns())
    @atomic phase::Int64            # 0: ready, 1: preparing, 2: recording, 3: finished, 4: error
    @atomic stop::Bool              # the recording is being stopped
    @atomic n::Int64                # recorded samples
    buffer::Matrix{Float64}         # last samples: arrival time and channels × samples (ring buffer)
    pending::Vector{Float64}        # samples not written to the file: arrival time and channels
    markers::Vector{@NamedTuple{time::Float64, type::String, value::String}}
    written::NTuple{2, Int64}       # samples and markers written to the files
    lock::ReentrantLock             # buffer, pending, markers
    event::Threads.Event            # wakes up the task that writes the files
    task::Union{Nothing, Task}      # acquisition
    writer::Union{Nothing, Task}    # writes the files
    error::Any                      # error that stopped the recording (nothing: none)
    closed::Bool                    # stopped with recorder_stop!()
end

"""
Experiment read from a TOML or JSON file (`test_load()`), presented with `test_run()`.
"""
mutable struct EXPERIMENT
    name::String                                        # name of the experiment
    file_name::String                                   # source file (absolute path)
    header::Dict{String, Any}                           # version, author, description, format
    seed::Union{Nothing, Int64}                         # random seed (nothing: a new one for each run)
    window::Dict{String, Any}                           # background, units
    stimuli::Dict{String, Dict{String, Any}}            # stimuli by name
    trials::Dict{String, Vector{Dict{String, Any}}}     # steps of each kind of trial
    blocks::Vector{Dict{String, Any}}                   # blocks in the order of presentation
    conditions::Dict{String, DataFrame}                 # tables of conditions by file name
end

# event of a rule: marker value, list of values or regular expression
const _BIN_EVENT = Union{String, Vector{String}, Regex}
# events of a rule in the order of time, each with its time window in seconds (`nothing`: the
# neighbouring event)
const _BIN_SEQ = Vector{Tuple{_BIN_EVENT, Union{Nothing, Tuple{Float64, Float64}}}}

"""
Rule that assigns events to a bin, created by `bin()` and used by `assign_bins!()`.
"""
struct BIN
    name::String            # name of the bin
    event::_BIN_EVENT       # event at time 0
    prev::_BIN_SEQ          # events before it
    next::_BIN_SEQ          # events after it
    not_prev::_BIN_SEQ      # events that must not be before it
    not_next::_BIN_SEQ      # events that must not be after it
    cols::NamedTuple        # values of the marker columns of the event
end

# results of the analysis functions of NEURO objects, e.g. psd(obj): the values (named tuple, as
# returned by the function) with everything that is needed to plot them: plot(result). They can
# be used as the named tuple of the values: r.p, r[:p], `p, f = r`
abstract type RESULT end

for T in (
    :SPECTRUM,      # channels (or pairs) × frequencies, e.g. psd()
    :SPECTROGRAM,   # frequencies × time, e.g. spectrogram()
    :TIMECOURSE,    # channels × time, e.g. erds()
    :CORRELATION,   # channels (or pairs) × lags, e.g. acor()
    :CONNECTIVITY,  # pairs of channels, e.g. granger()
    :PHASES,        # channels × epochs: phases at a time point, itpc()
)
    @eval struct $T{V <: NamedTuple} <: NA.RESULT
        measure::Symbol                 # function that calculated the values, e.g. :psd
        data::V                         # values, e.g. (p, f): powers and frequencies
        labels::Vector{String}          # channels, or pairs of channels ("F3–F4")
        channel_type::Vector{String}    # types of the channels
        bad::Vector{Bool}               # bad channels
        units::Vector{String}           # units of the signals of the channels
        locs::DataFrame                 # channel locations of the object
        header::Dict{Symbol, Any}       # settings (e.g. method, db), epochs, time of the signal
    end
end
