"""
Julia toolbox for analyzing neurophysiological data.

https://neuroanalyzer.org
"""

module NeuroAnalyzer

VERSION >= v"1.11.0" ||
    throw(ArgumentError("NeuroAnalyzer requires Julia 1.11.0 or above."))

# ------------------------------------------------------------------------------

# set constants

const VER = v"0.27.1-dev"
# false for the stable branch, true for the devel branch
const allow_wip = occursin("dev", string(VER))
const data_types = [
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
    "erp",
    "erf",
    "tpt",
]
const channel_types = [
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
const channel_units = [
    "μV", "mV", "V", "μV/m²", "fT", "fT/cm", "μM/mm", "m/s²", "μT", "°", "μS", "rad/s",
    "",
]
const fiducial_points = (
    nasion = (0.0, 1.03, -0.2),
    inion = (0.0, -1.03, -0.2),
    lpa = (-1.04, 0.2, -0.2),
    rpa = (1.04, 0.2, -0.2),
)
const PATH = normpath(joinpath(@__DIR__, ".."))

# ------------------------------------------------------------------------------

# preferences, resources and plugins are set in __init__() (at load time, not at precompilation)

progress_bar = true
verbose = true
exclude_bad_channels = false
exclude_bad_segments = false
colors = true
res_path = ""
plugins_path = ""

# ------------------------------------------------------------------------------

# load dependencies

const _NA_REQUIRED_PACKAGES = [
    "Artifacts",
    "Cairo",
    "ColorSchemes",
    "ComplexityMeasures",
    "ContinuousWavelets",
    "Crayons",
    "Dates",
    "Deconvolution",
    "DICOM",
    "Dierckx",
    "DSP",
    "Einsum",
    "FFTW",
    "FileIO",
    "FilePaths",
    "FindPeaks1D",
    "FourierTools",
    "FractalDimensions",
    "GeometryBasics",
    "Git",
    "GLMakie",
    "GR",
    "Gtk4",
    "Hurst",
    "ImageBinarization",
    "ImageCore",
    "ImageFiltering",
    "ImageIO",
    "ImageMorphology",
    "InformationMeasures",
    "Interpolations",
    "Jacobi",
    "JSON",
    "KernelDensity",
    "LibSerialPort",
    "LinearAlgebra",
    "LinRegOutliers",
    "Logging",
    "MAT",
    "MeshIO",
    "MLJ",
    "NaturalNeighbours",
    "NPZ",
    "Optim",
    "PiGPIO",
    "Pkg",
    "Plots",
    "Polynomials",
    "Preferences",
    "PrettyTables",
    "ProgressMeter",
    "Random",
    "REPL",
    "SavitzkyGolay",
    "ScatteredInterpolation",
    "StatsFuns",
    "StatsKit",
    "StatsModels",
    "StatsPlots",
    "TimeZones",
    "TOML",
    "Trapz",
    "WAV",
    "Wavelets",
    "WaveletsExt",
    "XDF",
]
for pkg in _NA_REQUIRED_PACKAGES
    @eval using $(Symbol(pkg))
end
# HDF5 files (NeuroAnalyzer files, SNIRF, NWB) are read and written with HDF5.jl, imported
# (not used) so that its exported names (e.g. attributes) do not clash with NeuroAnalyzer
# and other dependencies
using HDF5: HDF5
# NIfTI files are read with NIfTI.jl, imported (not used): it exports voxel_size, which is
# also a NeuroAnalyzer function (for MRI objects)
using NIfTI: NIfTI
# marching cubes (MRI surfaces), imported (not used): its exported names (MC, march) are generic
using MarchingCubes: MarchingCubes
# Delaunay triangulation (extrapolation of topographical maps), imported (not used): its exported
# names (triangulate, get_neighbours, ...) are generic
using DelaunayTriangulation: DelaunayTriangulation
# gzip-compressed files (FreeSurfer .mgz)
using CodecZlib: CodecZlib
# large sparse matrices of FIFF files (e.g. MRI interpolators of volume source spaces)
using SparseArrays: SparseArrays

# functions of Base and of dependencies that NeuroAnalyzer extends with methods
# (for NEURO objects, etc.) instead of defining functions of the same name, so
# that they do not clash when used together; the non-Base ones are re-exported
# (names exported by two packages extend one of them: plot → Makie, not Plots;
# entropy → StatsBase, not ImageQualityIndexes; transform → DataFrames, not MultivariateStats;
# trim! → StatsBase, not GridLayoutBase)
import Base: chop, cis, filter, filter!, summary
import DataFrames: describe, transform
import DSP: coherence, resample, rms, spectrogram
import GLMakie: plot
import ImageFiltering: reflect
import LinearAlgebra: normalize, reflect!
import StatsKit.StatsBase: entropy, sem, standardize, trim, trim!, zscore
import Wavelets: downsample, upsample

# ------------------------------------------------------------------------------

# Gtk4 modifiers

const mask_shift = Gtk4.ModifierType_SHIFT_MASK
const mask_ctrl = Gtk4.ModifierType_CONTROL_MASK
const mask_alt = Gtk4.ModifierType_ALT_MASK

# ------------------------------------------------------------------------------
# internal helpers
# ------------------------------------------------------------------------------

"""Planar interpolation methods (`imethod`): ScatteredInterpolation.jl, NaturalNeighbours.jl and spherical spline."""
const _IMETHODS = [:sh, :mq, :imq, :tp, :nn, :ga, :sib, :sib1, :lap, :far, :hiy, :tri, :sph]

""" Columns that hold numeric coordinate data in a locations DataFrame."""
const _LOCS_COORD_COLS = [
    "loc_x", "loc_y", "loc_z",
    "loc_radius", "loc_theta",
    "loc_radius_sph", "loc_theta_sph", "loc_phi_sph",
]

"""Keyword arguments applied to every locked/non-interactive Axis."""
const _AXIS_LOCK_KWARGS = (
    xzoomlock = true,
    yzoomlock = true,
    xpanlock  = true,
    ypanlock  = true,
    xrectzoom = false,
    yrectzoom = false,
)

"""Keyword arguments applied to every time x-axis."""
const _TIME_AXIS_KWARGS = (
    xticks             = LinearTicks(10),
    xminorticksvisible = true,
    xminorticks        = IntervalsBetween(10),
)

# logarithmic frequency axis: major ticks at 1-2-5 steps, minor ticks at 1-9 × 10^k
const _LOG_FRQ_TICKS = [m * 10.0^k for k = -2:3 for m in (1, 2, 5)]
const _LOG_FRQ_MINORTICKS = [m * 10.0^k for k = -2:3 for m = 1:9]

"""Keyword arguments applied to every frequency axis (`axis`: `:x` or `:y`; `frq`: `:lin` or `:log`)."""
function _frq_axis_kwargs(frq::Symbol; axis::Symbol = :x)::NamedTuple
    if frq === :lin
        ticks = LinearTicks(15)
        minorticks = IntervalsBetween(10)
        scale = identity
    else
        ticks = (
            _LOG_FRQ_TICKS,
            [isinteger(v) ? string(Int(v)) : string(v) for v in _LOG_FRQ_TICKS],
        )
        minorticks = _LOG_FRQ_MINORTICKS
        scale = log10
    end
    names = Symbol.(string(axis) .* ["ticks", "minorticksvisible", "minorticks", "scale"])
    return NamedTuple{Tuple(names)}((ticks, true, minorticks, scale))
end

"""Apply standard font sizes to an Axis."""
function _style_axis!(ax)
    ax.titlesize      = 18
    ax.xlabelsize     = 18
    ax.ylabelsize     = 18
    ax.xticklabelsize = 12
    ax.yticklabelsize = 12
    return ax
end

# ------------------------------------------------------------------------------

# define structures

mutable struct HEADER
    subject::Dict
    recording::Dict
    notes::String
end

mutable struct NEURO
    header::NeuroAnalyzer.HEADER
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
    header::NeuroAnalyzer.HEADER,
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
    measures::Dict{Symbol, Any}     # cached measures (:erp, :psd, :tf), see study_measure!()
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
    a[4, :] == [0, 0, 0, 1] || throw(ArgumentError("The last row of affine must be [0 0 0 1]."))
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
        k => Matrix{Float64}(v isa AbstractVector ? reshape(v, :, 1) : v) for (k, v) in values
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
            throw(ArgumentError("conductivity must have $(length(surfaces)) values (one per surface)."))
        all(c -> isfinite(c) && c > 0, conductivity) ||
            throw(ArgumentError("conductivity must be > 0."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        all(s -> s.frame === frame, surfaces) ||
            throw(ArgumentError("all surfaces must be in the frame of the model (:$frame)."))
        for (i, s) in enumerate(surfaces)
            _check_closed(s, "surfaces[$i]")
        end
        # normals outwards and nesting (necessary condition): enclosed volumes > 0, increasing
        vol = [_mesh_signed_volume(s.vertices, s.faces) for s in surfaces]
        all(>(0), vol) ||
            throw(ArgumentError("surfaces must be oriented with the normals pointing outwards."))
        issorted(vol; lt = <=) ||
            throw(ArgumentError("surfaces must be ordered innermost first (increasing enclosed volume)."))
        method in _BEM_METHODS || throw(ArgumentError("method must be one of $(_BEM_METHODS)."))
        if !isempty(solution)
            nsol = sum(s -> method === :linear ? size(s.vertices, 1) : size(s.faces, 1), surfaces)
            size(solution) == (nsol, nsol) ||
                throw(ArgumentError("solution must be $nsol × $nsol for method = :$method."))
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
        size(normals) == size(pos) || throw(ArgumentError("normals must have the size of pos."))
        all(isfinite, pos) && all(isfinite, normals) ||
            throw(ArgumentError("pos and normals must be finite."))
        length(space) == n && length(vertices) == n ||
            throw(ArgumentError("space and vertices must have one value per source."))
        ns = length(spaces)
        length(kind) == ns && length(triangles) == ns ||
            throw(ArgumentError("kind and triangles must have one value per space."))
        all(in(_SRC_KINDS), kind) || throw(ArgumentError("kind must be one of $(_SRC_KINDS)."))
        all(s -> 1 <= s <= ns, space) || throw(ArgumentError("space must be in [1, $ns]."))
        issorted(space) || throw(ArgumentError("sources must be ordered by space."))
        for i in 1:ns
            ni = count(==(i), space)
            ni > 0 || throw(ArgumentError("space $(spaces[i]) has no sources."))
            t = triangles[i]
            size(t, 2) == 3 || throw(ArgumentError("triangles[$i] must have 3 columns."))
            all(x -> 1 <= x <= ni, t) ||
                throw(ArgumentError("triangles[$i] must be in [1, $ni] (sources of space $(spaces[i]))."))
        end
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        return new(pos, normals, space, vertices, spaces, kind, triangles, frame, header, history)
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
        size(cov) == (n, n) || throw(ArgumentError("cov must be $n × $n (one row and column per channel)."))
        length(channel_type) == n && length(units) == n ||
            throw(ArgumentError("channel_type and units must have one value per channel."))
        allunique(labels) || throw(ArgumentError("labels must be unique."))
        all(isfinite, cov) || throw(ArgumentError("cov must be finite."))
        isapprox(cov, cov'; rtol = 1e-8, atol = 1e-12 * maximum(abs, cov; init = 0.0)) ||
            throw(ArgumentError("cov must be symmetric."))
        nfree >= 0 || throw(ArgumentError("nfree must be ≥ 0."))
        0 <= shrinkage <= 1 || throw(ArgumentError("shrinkage must be in [0, 1]."))
        reg >= 0 || throw(ArgumentError("reg must be ≥ 0."))
        return new(cov, labels, channel_type, units, nfree, method, shrinkage, reg, header, history)
    end
end

# covariance of channels with known types (e.g. a diagonal model of the sensor noise)
NOISECOV(
    cov::AbstractMatrix{<:Real},
    labels::AbstractVector{<:AbstractString},
    channel_type::AbstractVector{<:AbstractString};
    units::AbstractVector{<:AbstractString} = [get(Dict("eeg" => "μV", "mag" => "fT", "grad" => "fT/cm"), t, "") for t in channel_type],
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
# per A·m (EEG: V, magnetometers: T, gradiometers: T/m), see header[:units]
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
            throw(ArgumentError("labels and channel_type must have one value per row of gain."))
        orientation in _FWD_ORIENTATIONS ||
            throw(ArgumentError("orientation must be one of $(_FWD_ORIENTATIONS)."))
        ncol = (orientation === :free ? 3 : 1) * size(src.pos, 1)
        size(gain, 2) == ncol ||
            throw(ArgumentError("gain must have $ncol columns ($(orientation) orientation, $(size(src.pos, 1)) sources)."))
        all(isfinite, gain) || throw(ArgumentError("gain must be finite."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        src.frame === frame ||
            throw(ArgumentError("src must be in the frame of the forward solution (:$frame)."))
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
            throw(ArgumentError("data must have 1 (scalar) or 3 (vector) components per source."))
        size(data, 3) == length(time) ||
            throw(ArgumentError("data must have one column per time point ($(length(time)) time points)."))
        isempty(time) && throw(ArgumentError("time must not be empty."))
        all(isfinite, time) || throw(ArgumentError("time must be finite."))
        (length(time) == 1 || all(>(0), diff(time))) ||
            throw(ArgumentError("time must be strictly increasing."))
        all(isfinite, data) || throw(ArgumentError("data must be finite."))
        measure in _STC_MEASURES || throw(ArgumentError("measure must be one of $(_STC_MEASURES)."))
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
    throw(ArgumentError("data must be sources × time points or sources × 3 × time points.")),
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
        length(channel_type) == nch || throw(ArgumentError("channel_type must have one value per channel."))
        orientation in _FWD_ORIENTATIONS ||
            throw(ArgumentError("orientation must be one of $(_FWD_ORIENTATIONS)."))
        ncol = (orientation === :free ? 3 : 1) * size(src.pos, 1)
        size(source_nn) == (ncol, 3) || throw(ArgumentError("source_nn must be $ncol × 3."))
        length(source_cov) == ncol || throw(ArgumentError("source_cov must have $ncol values."))
        size(whitener, 2) == nch || throw(ArgumentError("whitener must have one column per channel."))
        k = length(sing)
        size(eigen_fields) == (k, size(whitener, 1)) ||
            throw(ArgumentError("eigen_fields must be $k × $(size(whitener, 1))."))
        size(eigen_leads) == (ncol, k) || throw(ArgumentError("eigen_leads must be $ncol × $k."))
        0 <= loose <= 1 || throw(ArgumentError("loose must be in [0, 1]."))
        orientation === :fixed && loose != 0 && throw(ArgumentError("loose must be 0 for a fixed orientation."))
        frame in _MRI_FRAMES || throw(ArgumentError("frame must be one of $(_MRI_FRAMES)."))
        src.frame === frame || throw(ArgumentError("src must be in the frame of the inverse operator (:$frame)."))
        return new(
            labels, channel_type, src, orientation, loose, depth, source_nn, source_cov,
            whitener, eigen_fields, sing, eigen_leads, noise_cov, frame, header, history,
        )
    end
end

# non-invasive brain stimulation (NIBS): columns of the montage elements
const _NIBS_POS_COLS = [:label, :x, :y, :z, :ydir, :ydir_x, :ydir_y, :ydir_z]
const _NIBS_TES_COLS = [_NIBS_POS_COLS; [:channel, :current, :shape, :width, :height, :thickness]]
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
        isempty(miss) || throw(ArgumentError("elements must have the columns $(join(":" .* string.(miss), ", "))."))
        n = DataFrames.nrow(elements)
        n >= (type === :tes ? 2 : 1) ||
            throw(ArgumentError(type === :tes ? "A TES montage must have ≥ 2 electrodes." : "A TMS montage must have ≥ 1 coil position."))
        for (i, r) in enumerate(eachrow(elements))
            !isempty(r.label) || all(isfinite, (r.x, r.y, r.z)) ||
                throw(ArgumentError("Element $i must have a label or coordinates (x, y, z)."))
        end
        if type === :tes
            all(s -> s in _NIBS_SHAPES, elements.shape) ||
                throw(ArgumentError("shape must be one of $(join(":" .* string.(_NIBS_SHAPES), ", "))."))
            # custom shapes (e.g. imported): size may be unknown (NaN)
            all(
                r -> r.width > 0 && r.height > 0 || r.shape === :custom && isnan(r.width) && isnan(r.height),
                eachrow(elements),
            ) || throw(ArgumentError("width and height must be > 0 mm."))
            all(t -> !isempty(t) && all(>(0), t), elements.thickness) ||
                throw(ArgumentError("thickness must be ≥ 1 value > 0 mm per electrode."))
            all(isfinite, elements.current) || throw(ArgumentError("current must be finite."))
            # one current per channel; the currents of the channels sum to 0
            ch = unique(elements.channel)
            all(>=(1), ch) || throw(ArgumentError("channel must be ≥ 1."))
            i_ch = [unique(elements.current[elements.channel .== c]) for c in ch]
            all(==(1) ∘ length, i_ch) ||
                throw(ArgumentError("Electrodes of the same channel must have the same current."))
            abs(sum(first.(i_ch))) <= 1e-9 * max(1.0, maximum(abs, elements.current)) ||
                throw(ArgumentError("The currents of the channels must sum to 0 mA (sum: $(sum(first.(i_ch))) mA)."))
        else
            all(>=(0), elements.distance) || throw(ArgumentError("distance must be ≥ 0 mm."))
            all(d -> isnan(d) || d > 0, elements.didt) || throw(ArgumentError("didt must be > 0 A/µs."))
            all(i -> isnan(i) || 0 < i <= 100, elements.intensity) ||
                throw(ArgumentError("intensity must be in (0, 100] % MSO."))
        end
        return new(type, elements, cap, frame, header)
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
            ArgumentError("type must be one of $(join(":" .* string.((_NIBS_TES_TYPES..., _NIBS_TMS_TYPES...)), ", "))."),
        )
        mt = type in _NIBS_TES_TYPES ? :tes : :tms
        montage.type === mt || throw(ArgumentError("A $type protocol requires a :$mt montage."))
        mt === :tes && duration <= 0 && throw(ArgumentError("duration must be > 0 s."))
        duration >= 0 || throw(ArgumentError("duration must be ≥ 0 s."))
        ramp_in >= 0 && ramp_out >= 0 || throw(ArgumentError("ramp_in and ramp_out must be ≥ 0 s."))
        ramp_in + ramp_out <= duration ||
            throw(ArgumentError("ramp_in + ramp_out must be ≤ duration ($duration s)."))
        sessions >= 1 || throw(ArgumentError("sessions must be ≥ 1."))
        return new(type, montage, waveform, duration, ramp_in, ramp_out, sham, sessions, header)
    end
end

# ------------------------------------------------------------------------------

# load NA functions

include("na/internal.jl")
include("na/setup.jl")
include("na/plugins.jl")

# load sub-modules

# dependencies
include("deps/PhaseSlopeIndex.jl/PhaseSlopeIndex.jl")
include("deps/FIRLSFilterDesign.jl/FIRLSFilterDesign.jl")
include("deps/Simpson.jl/Simpson.jl")

# internal
include("internal/channels.jl")
include("internal/history.jl")
include("internal/check.jl")
include("internal/convolution.jl")
include("internal/create_header.jl")
include("internal/edf.jl")
include("internal/epochs.jl")
include("internal/fiff.jl")
include("internal/fiff_write.jl")
include("internal/fir_response.jl")
include("internal/gdf_etp.jl")
include("internal/gradient.jl")
include("internal/gui.jl")
include("internal/hdf5.jl")
include("internal/nwb.jl")
include("internal/interpolate.jl")
include("internal/topo.jl")
include("internal/labeled_matrix.jl")
include("internal/labels.jl")
include("internal/len.jl")
include("internal/locs.jl")
include("internal/map_channels.jl")
include("internal/markers.jl")
include("internal/mesh.jl")
include("internal/misc.jl")
include("internal/ml.jl")
include("internal/tpt.jl")
include("internal/plots.jl")
include("internal/recorder.jl")
include("internal/reflect_chop.jl")
include("internal/select.jl")
include("internal/cm.jl")
include("internal/tester.jl")
include("internal/time.jl")
include("internal/wl2ext.jl")
include("internal/vec.jl")

# utils
include("utils/apply.jl")
include("utils/array.jl")
include("utils/channel.jl")
include("utils/fft.jl")
include("utils/filter.jl")
include("utils/findpeaks.jl")
include("utils/frequency.jl")
include("utils/generate.jl")
include("utils/gradient.jl")
include("utils/info.jl")
include("utils/labels.jl")
include("utils/matrix.jl")
include("utils/misc.jl")
include("utils/note.jl")
include("utils/pad.jl")
include("utils/phase.jl")
include("utils/play.jl")
include("utils/time.jl")
include("utils/to_df.jl")
include("utils/vector.jl")
include("utils/view_header.jl")
include("utils/wavelets.jl")
include("utils/fwhm.jl")
include("utils/mri.jl")
include("utils/head_frame.jl")
include("utils/coregister.jl")
include("utils/source_space.jl")
include("utils/scalp_surface.jl")
include("utils/merge_surfaces.jl")
include("utils/stc_surface.jl")
include("utils/mri_coordinates.jl")

# io
include("io/export.jl")
include("io/export_bv.jl")
include("io/export_edf.jl")
include("io/export_nwb.jl")
include("io/export_bids.jl")
include("io/export_csv.jl")
include("io/export_fiff.jl")
include("io/export_history.jl")
include("io/export_locs.jl")
include("io/export_markers.jl")
include("io/export_snirf.jl")
include("io/import_alice4.jl")
include("io/import_amica.jl")
include("io/import_annot.jl")
include("io/import_bdf.jl")
include("io/import_cov.jl")
include("io/import_bem.jl")
include("io/import_bids.jl")
include("io/import_besa.jl")
include("io/import_bv.jl")
include("io/import_cnt.jl")
include("io/import_csv.jl")
include("io/import_dat.jl")
include("io/import_dicom.jl")
include("io/import_digitrack.jl")
include("io/import_dtee.jl")
include("io/import_dig.jl")
include("io/import_duomag.jl")
include("io/import_edf_annotations.jl")
include("io/import_markers.jl")
include("io/import_edf.jl")
include("io/import_fiff.jl")
include("io/import_fwd.jl")
include("io/import_ft.jl")
include("io/import_hpi.jl")
include("io/import_gdf.jl")
include("io/import.jl")
include("io/import_locs.jl")
include("io/import_mgh.jl")
include("io/import_montage.jl")
include("io/import_ncs.jl")
include("io/import_nifti.jl")
include("io/import_nirs.jl")
include("io/import_nirx.jl")
include("io/import_npy.jl")
include("io/import_nwb.jl")
include("io/import_set.jl")
include("io/import_snirf.jl")
include("io/import_stl.jl")
include("io/import_src.jl")
include("io/import_stc.jl")
include("io/import_inv.jl")
include("io/import_surf.jl")
include("io/export_mne.jl")
include("io/export_misc.jl")
include("io/export_trans.jl")
include("io/export_stc.jl")
include("io/import_trans.jl")
include("io/import_tri.jl")
include("io/import_inflated.jl")
include("io/import_simnibs.jl")
include("io/import_bst_surf.jl")
include("io/import_bst_mri.jl")
include("io/import_ft_surf.jl")
include("io/import_landmarks.jl")
include("io/import_thymatron.jl")
include("io/import_xdf.jl")
include("io/load_locs.jl")
include("io/save_load.jl")

# locs
include("locs/add_locs.jl")
include("locs/center.jl")
include("locs/convert.jl")
include("locs/coord.jl")
include("locs/details.jl")
include("locs/edit.jl")
include("locs/edit_gui.jl")
include("locs/flip.jl")
include("locs/generate.jl")
include("locs/origin.jl")
include("locs/rotate.jl")
include("locs/scale.jl")
include("locs/swap.jl")

# edit
include("edit/channel.jl")
include("edit/create.jl")
include("edit/delete_channel.jl")
include("edit/reorder_channels.jl")
include("edit/delete_epoch.jl")
include("edit/equalize_epochs.jl")
include("edit/delete_optode.jl")
include("edit/reject.jl")
include("edit/epoch.jl")
include("edit/extract.jl")
include("edit/join_epoch.jl")
include("edit/lrinterpolate.jl")
include("edit/marker.jl")
include("edit/mlinterpolate.jl")
include("edit/plinterpolate.jl")
include("edit/reflect_chop.jl")
include("edit/remove_pops.jl")
include("edit/repair_boundaries.jl")
include("edit/sphinterpolate.jl")
include("edit/trim.jl")
include("edit/vch.jl")

# process
include("process/add_signal.jl")
include("process/artrem_cwd.jl")
include("process/bpsplit.jl")
include("process/cbp.jl")
include("process/chpi.jl")
include("process/csd.jl")
include("process/cwd.jl")
include("process/denoise_fft.jl")
include("process/denoise_wavelet.jl")
include("process/denoise_wien.jl")
include("process/derivative.jl")
include("process/detrend.jl")
include("process/dwd.jl")
include("process/emd.jl")
include("process/edit_montage.jl")
include("process/erp.jl")
include("process/fconv.jl")
include("process/filter.jl")
include("process/filter_g.jl")
include("process/filter_mavg.jl")
include("process/filter_mmed.jl")
include("process/filter_poly.jl")
include("process/filter_sg.jl")
include("process/ica.jl")
include("process/ica_infomax.jl")
include("process/ica_amica.jl")
include("process/intensity2od.jl")
include("process/maxwell.jl")
include("process/normalize.jl")
include("process/normpower.jl")
include("process/npl.jl")
include("process/od2conc.jl")
include("process/nirs_tddr.jl")
include("process/nirs_ssr.jl")
include("process/pca.jl")
include("process/reference.jl")
include("process/remove_dc.jl")
include("process/remove_powerline.jl")
include("process/iir.jl")
include("process/zapline.jl")
include("process/cleanline.jl")
include("process/resample.jl")
include("process/ssp.jl")
include("process/standardize.jl")
include("process/taper.jl")
include("process/tconv.jl")
include("process/wbp.jl")

# stats
include("stats/bootstrap.jl")
include("stats/ci.jl")
include("stats/cluster.jl")
include("stats/correlation.jl")
include("stats/crit.jl")
include("stats/descriptive.jl")
include("stats/linreg.jl")
include("stats/make_table.jl")
include("stats/mass.jl")
include("stats/misc.jl")
include("stats/outliers.jl")
include("stats/p.jl")
include("stats/pca.jl")
include("stats/se.jl")
include("stats/summary.jl")
include("stats/zscore.jl")

# analyze
include("analyze/acor.jl")
include("analyze/acov.jl")
include("analyze/acw.jl")
include("analyze/aecor.jl")
include("analyze/amp.jl")
include("analyze/ampdiff.jl")
include("analyze/axc2frq.jl")
include("analyze/asy_idx.jl")
include("analyze/band_mpower.jl")
include("analyze/band_power.jl")
include("analyze/coherence.jl")
include("analyze/wcoherence.jl")
include("analyze/corm.jl")
include("analyze/covm.jl")
include("analyze/noise_cov.jl")
include("analyze/cosim.jl")
include("analyze/cph.jl")
include("analyze/corr.jl")
include("analyze/cpsd.jl")
include("analyze/dirinrg.jl")
include("analyze/dissimilarity.jl")
include("analyze/entropy.jl")
include("analyze/envelopes.jl")
include("analyze/erop.jl")
include("analyze/eros.jl")
include("analyze/erp.jl")
include("analyze/fooof.jl")
include("analyze/frqinst.jl")
include("analyze/ftt.jl")
include("analyze/ged.jl")
include("analyze/gfp.jl")
include("analyze/granger.jl")
include("analyze/ghexp.jl")
include("analyze/hfd.jl")
include("analyze/hjorth.jl")
include("analyze/hmspectrum.jl")
include("analyze/hrv.jl")
include("analyze/nirs_quality.jl")
include("analyze/nirs_glm.jl")
include("analyze/ispc.jl")
include("analyze/itpc.jl")
include("analyze/lat_idx.jl")
include("analyze/mdiff.jl")
include("analyze/mep_peaks.jl")
include("analyze/mi.jl")
include("analyze/msci95.jl")
include("analyze/pacor.jl")
include("analyze/peak.jl")
include("analyze/phdiff.jl")
include("analyze/phs.jl")
include("analyze/pli.jl")
include("analyze/dpli.jl")
include("analyze/wpli.jl")
include("analyze/plv.jl")
include("analyze/iplv.jl")
include("analyze/psa.jl")
include("analyze/psi.jl")
include("analyze/psd.jl")
include("analyze/psd_rel.jl")
include("analyze/psd_slope.jl")
include("analyze/rms.jl")
include("analyze/sef.jl")
include("analyze/segments.jl")
include("analyze/snr.jl")
include("analyze/specseg.jl")
include("analyze/spectrogram.jl")
include("analyze/stationarity.jl")
include("analyze/stats.jl")
include("analyze/std.jl")
include("analyze/sumsim.jl")
include("analyze/sym_idx.jl")
include("analyze/tkeo.jl")
include("analyze/total_power.jl")
include("analyze/tpt.jl")
include("analyze/transform.jl")
include("analyze/vartest.jl")
include("analyze/xcor.jl")
include("analyze/xcov.jl")
include("analyze/zip.jl")

# plots
include("plots/cairo.jl")
include("plots/misc.jl")
include("plots/plot_filter.jl")
include("plots/plot_locs.jl")
include("plots/plot_locs3d.jl")
include("plots/plot_locs_nirs.jl")
include("plots/plot_gridlocs.jl")
include("plots/plot_save.jl")
include("plots/plot_topo.jl")
include("plots/plot_hb.jl")
include("plots/plot_ica.jl")
include("plots/plot_connectivity_circle.jl")
include("plots/plot_coherence.jl")
include("plots/plot_granger.jl")
include("plots/plot_efield.jl")
include("plots/plot_stats.jl")
include("plots/plot_pca.jl")
include("plots/plot_matrix.jl")
include("plots/plot_acf.jl")
include("plots/plot_phase.jl")
include("plots/plot_tf.jl")
include("plots/plot_dipole.jl")
include("plots/plot_slices.jl")
include("plots/plot_surface.jl")
include("plots/plot_stc.jl")
include("plots/plot_volume.jl")
include("plots/plot_erp.jl")
include("plots/plot_mep.jl")
include("plots/plot_phs.jl")
include("plots/plot_psd.jl")
include("plots/plot_spectrogram.jl")
include("plots/plot.jl")
include("plots/plot_signal_cont1.jl")
include("plots/plot_signal_cont2.jl")
include("plots/plot_signal_ep.jl")

# recorder
include("recorder/edar.jl")
include("recorder/rt_plotter.jl")

# tester
include("tester/ftt.jl")
include("tester/iavh.jl")
include("tester/tpt.jl")
include("tester/test_run.jl")

# stim
include("stim/ect.jl")
include("stim/nibs.jl")
include("stim/tes.jl")

# modeling
include("model/whitener.jl")
include("model/inverse.jl")
include("model/dipole_fit.jl")
include("model/forward.jl")
include("model/efield.jl")
include("model/nibs_model.jl")

# study (group-level analysis)
include("study/study.jl")
include("study/save_load.jl")
include("study/apply.jl")
include("study/measure.jl")
include("study/average.jl")
include("study/stats.jl")
include("study/plot.jl")

# ------------------------------------------------------------------------------

# code in __init__() runs every time the package is loaded
# top-level code runs only once, when the package is precompiled
function __init__()
    # load preferences
    global progress_bar = @load_preference("progress_bar", true)
    global verbose = @load_preference("verbose", true)
    global exclude_bad_channels =
        @load_preference("exclude_bad_channels", @load_preference("exclude_bads", false))
    global exclude_bad_segments = @load_preference("exclude_bad_segments", false)
    global colors = @load_preference("colors", true)

    # show major parameters
    _info("NeuroAnalyzer v$(NeuroAnalyzer.VER)")
    _info("NeuroAnalyzer path: $(NeuroAnalyzer.PATH)")
    _info("Preferences")
    _info("  Progress bar: $progress_bar")
    _info("  Verbose: $verbose")
    _info("  Colors: $colors")
    _info("  Exclude bad channels: $exclude_bad_channels")
    _info("  Exclude bad segments: $exclude_bad_segments")
    _info("System info")
    _info("  Free memory: $(round(Sys.free_memory() / 2^20, digits = 1)) MB")
    _info("  Threads: $(Threads.nthreads()) (CPU threads: $(Sys.CPU_THREADS))")
    
    # set package options
    # FFTW: one thread - most transforms are small (Welch / STFT segments, wavelets) and many run
    # inside Julia-threaded loops; multi-threaded FFTW makes them ~100× slower (thread overhead and
    # oversubscription), and large single transforms gain nothing
    FFTW.set_num_threads(1)
    _info("  FFTW Threads: 1")
    BLAS.set_num_threads(max(1, Sys.CPU_THREADS - 1))
    _info("  BLAS Threads: $(max(1, Sys.CPU_THREADS - 1))")

    # setup resources
    global res_path = joinpath(artifact"NeuroAnalyzer_resources", "neuroanalyzer-resources")
    _info("Resources path: $res_path")
    
    # load plugins (not while another package that depends on NeuroAnalyzer is
    # being precompiled: plugins are included into this module)
    global plugins_path = joinpath(homedir(), "NeuroAnalyzer", "plugins")
    _info("Plugins path: $plugins_path")
    if ccall(:jl_generating_output, Cint, ()) == 0
        _info("Loading plugins")
        try
            isdir(plugins_path) || mkpath(plugins_path)
            isempty(readdir(plugins_path)) || plugins_reload()
        catch err
            _warn("Plugins could not be loaded: $err")
        end
    end

    return nothing
end

end # NeuroAnalyzer
