"""
Julia toolbox for analyzing neurophysiological data.

https://neuroanalyzer.org
"""

module NeuroAnalyzer

# short name of the module, used in its code and tests (not exported)
const NA = NeuroAnalyzer

VERSION >= v"1.11.0" ||
    throw(ArgumentError("NeuroAnalyzer requires Julia 1.11.0 or above."))

# ------------------------------------------------------------------------------

# set constants

const _VER = v"0.28.0-dev"
const _FIDUCIAL_POINTS = (
    nasion = (0.0, 1.03, -0.2),
    inion = (0.0, -1.03, -0.2),
    lpa = (-1.04, 0.2, -0.2),
    rpa = (1.04, 0.2, -0.2),
)
const _PATH = normpath(joinpath(@__DIR__, ".."))

# ------------------------------------------------------------------------------

# preferences, resources and plugins are set in __init__() (at load time, not at precompilation)

# preferences: values of the session; the code reads them with `_verbose()` etc., which also use
# the task-local values of with_prefs() (see setup/prefs.jl)
progress_bar::Bool = true
verbose::Bool = true
exclude_bad_channels::Bool = false
exclude_bad_segments::Bool = false
colors::Bool = true
res_path = ""
plugins_path = ""

# ------------------------------------------------------------------------------

# load dependencies; info() lists all packages of [deps] of Project.toml

# packages whose exported names are used directly

# resources of NeuroAnalyzer (pictures, sounds, electrode positions, ...)
using Artifacts
# combining and resizing of figures (`plot2canvas()`), raster pictures in PDF and SVG files
using Cairo
# permutation entropy
using ComplexityMeasures
# continuous wavelet transform
using ContinuousWavelets
# tables: markers, channel locations, epochs, results
using DataFrames
# dates and times of recordings
using Dates
# cubic splines: envelopes, empirical mode decomposition
using Dierckx
# Euclidean distances
using Distances
# probability distributions: p-values, critical values, confidence intervals
using Distributions
# filters, windows, resampling, power spectra, Hilbert transform
using DSP
# fast Fourier transform
using FFTW
# detection of peaks
using FindPeaks1D
# Higuchi fractal dimension
using FractalDimensions
# points, rectangles and meshes (plots, STL files)
using GeometryBasics
# installation and update of plugins
using Git
# linear regression
using GLM
# plots, interactive windows, presentation of stimuli (NeuroTester)
using GLMakie
# Hurst exponents
using Hurst
# statistical tests: correlation, equality of variances, stationarity
using HypothesisTests
# smoothing of maps and volumes
using ImageFiltering
# linear and cubic interpolation, gradients
using Interpolations
# kernel density estimation (differential entropy)
using KernelDensity
# serial ports (NeuroRecorder, NeuroTester)
using LibSerialPort
# matrix operations and decompositions
using LinearAlgebra
# MATLAB files
using MAT
# principal and independent component analysis
using MultivariateStats
# NumPy files
using NPZ
# preferences saved between sessions
using Preferences
# printing of tables
using PrettyTables
# progress bars
using ProgressMeter
# random numbers
using Random
# Savitzky-Golay filter
using SavitzkyGolay
# interpolation of topographical maps: radial basis functions, nearest neighbor, Shepard
using ScatteredInterpolation
# mean, median, variance, correlation, quantiles
using Statistics
# z-scores, ranks, skewness, kurtosis, auto- and cross-correlation, histograms, sampling
using StatsBase
# sound files
using WAV
# discrete wavelet transform, denoising
using Wavelets
# XDF files (Lab Streaming Layer)
using XDF

# packages used only by their names (e.g. `HDF5.h5open()`)
# their exported names are generic or clash with NeuroAnalyzer or with other dependencies

# task-local preferences (see setup/prefs.jl)
using Base: ScopedValues
# times of the flips reported by the X server (NeuroTester)
using Xorg_libxcb_jll: Xorg_libxcb_jll
# vector graphics (`plot_save()`); loading it changes the active backend of Makie, which is
# restored in __init__()
using CairoMakie: CairoMakie
# gzip-compressed files (FreeSurfer .mgz, FIFF .fif.gz)
using CodecZlib: CodecZlib
# CSV and TSV files
using CSV: CSV
# extrapolation of topographical maps
using DelaunayTriangulation: DelaunayTriangulation
# DICOM files (MRI)
using DICOM: DICOM
# XML files
using EzXML: EzXML
# reading and writing of pictures, reading of STL meshes
using FileIO: FileIO
# HDF5 files (NeuroAnalyzer files, SNIRF, NWB)
using HDF5: HDF5
# formats of pictures, e.g. PNG (used by FileIO)
using ImageIO: ImageIO
# JSON files (BIDS, studies, experiments)
using JSON: JSON
# local regression (`smooth()`)
using Loess: Loess
# turning log messages of other packages off and on
using Logging: Logging
# marching cubes (MRI surfaces)
using MarchingCubes: MarchingCubes
# format of STL meshes (used by FileIO)
using MeshIO: MeshIO
# interpolation of topographical maps: natural neighbors
using NaturalNeighbours: NaturalNeighbours
# NIfTI files
using NIfTI: NIfTI
# minimization: dipole fitting, gamma of the monitor
using Optim: Optim
# polynomial detrending
using Polynomials: Polynomials
# large sparse matrices of FIFF files (e.g. MRI interpolators of volume source spaces)
using SparseArrays: SparseArrays
# formulas of regression models
using StatsModels: StatsModels
# texts in legacy encodings (Nihon Kohden recordings)
using StringEncodings: StringEncodings
# TOML files (experiments, logs), headers of recordings
using TOML: TOML
# playback of sounds with a low latency (NeuroTester); the libraries without PortAudio.jl, which
# searches for sound devices whenever it is loaded and cannot be loaded without ALSA
using alsa_plugins_jll: alsa_plugins_jll
using libportaudio_jll: libportaudio
# JPEG 2000 images of DICOM files
using OpenJpeg_jll: libopenjp2

# functions of Base and of dependencies that NeuroAnalyzer extends with methods
# (for NEURO objects, etc.) instead of defining functions of the same name, so
# that they do not clash when used together; the non-Base ones are re-exported
# (names exported by two packages extend one of them: transform → DataFrames, not
# MultivariateStats; trim! → StatsBase, not GridLayoutBase)
import Base: chop, cis, filter, filter!
import DataFrames: transform
import DSP: coherence, resample, rms, spectrogram
import GLMakie: plot
import ImageFiltering: reflect
# (in the REPL, edit() also opens source files)
import InteractiveUtils: edit
import LinearAlgebra: normalize, reflect!
import StatsBase: entropy, sem, standardize, trim, trim!, zscore
import Wavelets: denoise, downsample, upsample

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

# ticks are the same in all plots of one type: set them only with the constants and the function
# below (time, frequency and value axes)

"""Keyword arguments applied to every time x-axis."""
const _TIME_AXIS_KWARGS = (
    xticks             = LinearTicks(10),
    xminorticksvisible = true,
    xminorticks        = IntervalsBetween(5),
)

"""Keyword arguments applied to the y-axis of every line plot (e.g. amplitude or power)."""
const _VALUE_AXIS_KWARGS = (
    yticks             = LinearTicks(10),
    yminorticksvisible = true,
    yminorticks        = IntervalsBetween(5),
)

"""As `_VALUE_AXIS_KWARGS`, for low plots (e.g. several plots in rows)."""
const _VALUE_AXIS_LOW_KWARGS = (
    yticks             = LinearTicks(5),
    yminorticksvisible = true,
    yminorticks        = IntervalsBetween(2),
)

# logarithmic frequency axis: major ticks at 1-2-5 steps, minor ticks at 1-9 × 10^k
const _LOG_FRQ_TICKS = [m * 10.0^k for k = -2:3 for m in (1, 2, 5)]
const _LOG_FRQ_MINORTICKS = [m * 10.0^k for k = -2:3 for m = 1:9]

"""Keyword arguments applied to every frequency axis (`axis`: `:x` or `:y`; `frq`: `:lin` or `:log`)."""
function _frq_axis_kwargs(frq::Symbol; axis::Symbol = :x)::NamedTuple
    if frq === :lin
        ticks = LinearTicks(15)
        minorticks = IntervalsBetween(5)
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

include("structs.jl")

# ------------------------------------------------------------------------------

# load NA functions

include("setup/prefs.jl")
include("setup/internal.jl")
include("setup/setup.jl")
include("setup/plugins.jl")

# load sub-modules

# internal
include("internal/channels.jl")
include("internal/history.jl")
include("internal/check.jl")
include("internal/convolution.jl")
include("internal/create_header.jl")
include("internal/dicom_codecs.jl")
include("internal/edf.jl")
include("internal/epochs.jl")
include("internal/bins.jl")
include("internal/fiff.jl")
include("internal/fiff_write.jl")
include("internal/fir_response.jl")
include("internal/gdf_etp.jl")
include("internal/gradient.jl")
include("internal/gui.jl")
include("internal/hdf5.jl")
include("internal/nwb.jl")
include("internal/image.jl")
include("internal/interpolate.jl")
include("internal/topo.jl")
include("internal/kdtree.jl")
include("internal/ksg.jl")
include("internal/labeled_matrix.jl")
include("internal/labels.jl")
include("internal/len.jl")
include("internal/locs.jl")
include("internal/map_channels.jl")
include("internal/matread.jl")
include("internal/markers.jl")
include("internal/meg.jl")
include("internal/mep.jl")
include("internal/mesh.jl")
include("internal/mesh_crossing.jl")
include("internal/blas.jl")
include("internal/misc.jl")
include("internal/ml.jl")
include("internal/tpt.jl")
include("internal/plots.jl")
include("internal/results.jl")
include("internal/recorder.jl")
include("internal/recorder_serial.jl")
include("internal/reflect_chop.jl")
include("internal/select.jl")
include("internal/cm.jl")
include("internal/tester.jl")
include("internal/test_window.jl")
include("internal/test_log.jl")
include("internal/test_sound.jl")
include("internal/test_controls.jl")
include("internal/test_animation.jl")
include("internal/test_experiment.jl")
include("internal/time.jl")
include("internal/wl2ext.jl")
include("internal/vec.jl")
include("internal/xml.jl")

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
include("utils/info_object.jl")
include("utils/labels.jl")
include("utils/matrix.jl")
include("utils/misc.jl")
include("utils/pad.jl")
include("utils/phase.jl")
include("utils/time.jl")
include("utils/vector.jl")
include("utils/wavelets.jl")
include("utils/wavelet_packets.jl")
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
include("io/import_bins.jl")
include("io/import_besa.jl")
include("io/import_bv.jl")
include("io/import_ant.jl")
include("io/import_artemis123.jl")
include("io/import_artinis.jl")
include("io/import_bti.jl")
include("io/import_cnt.jl")
include("io/import_csv.jl")
include("io/import_dat.jl")
include("io/import_dicom.jl")
include("io/import_digitrack.jl")
include("io/import_dtee.jl")
include("io/import_dig.jl")
include("io/import_duomag.jl")
include("io/import_erpset.jl")
include("io/import_edf_annotations.jl")
include("io/import_markers.jl")
include("io/import_edf.jl")
include("io/import_egi.jl")
include("io/import_ctf.jl")
include("io/import_curry.jl")
include("io/import_fiff.jl")
include("io/import_fil.jl")
include("io/import_kit.jl")
include("io/import_fwd.jl")
include("io/import_ft.jl")
include("io/import_boxy.jl")
include("io/import_hitachi.jl")
include("io/import_shimadzu.jl")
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
include("io/import_nk.jl")
include("io/import_npy.jl")
include("io/import_nwb.jl")
include("io/import_openbci.jl")
include("io/import_set.jl")
include("io/import_set_ica.jl")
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
include("io/import_simnibs_head.jl")
include("io/export_simnibs.jl")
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
include("locs/edit.jl")
include("locs/edit_gui.jl")
include("locs/flip.jl")
include("locs/generate.jl")
include("locs/rotate.jl")
include("locs/scale.jl")
include("locs/shift.jl")
include("locs/swap.jl")

# edit
include("edit/channel.jl")
include("edit/bins.jl")
include("edit/create.jl")
include("edit/edit.jl")
include("edit/delete_channel.jl")
include("edit/reorder_channels.jl")
include("edit/equalize_channels.jl")
include("edit/delete_epoch.jl")
include("edit/equalize_epochs.jl")
include("edit/delete_optode.jl")
include("edit/reject.jl")
include("edit/artifact_table.jl")
include("edit/epoch.jl")
include("edit/extract.jl")
include("edit/join_epochs.jl")
include("edit/interpolate_channel.jl")
include("edit/lrinterpolate.jl")
include("edit/marker.jl")
include("edit/merge_epochs.jl")
include("edit/mlinterpolate.jl")
include("edit/plinterpolate.jl")
include("edit/reflect_chop.jl")
include("edit/remove_pops.jl")
include("edit/repair_boundaries.jl")
include("edit/responses.jl")
include("edit/sphinterpolate.jl")
include("edit/trim.jl")

# process
include("process/add_signal.jl")
include("process/artrem_cwd.jl")
include("process/bpsplit.jl")
include("process/cbp.jl")
include("process/chpi.jl")
include("process/csd.jl")
include("process/cwd.jl")
include("process/denoise.jl")
include("process/denoise_fft.jl")
include("process/denoise_wavelet.jl")
include("process/denoise_wien.jl")
include("process/derivative.jl")
include("process/detrend.jl")
include("process/dwd.jl")
include("process/emd.jl")
include("process/edit_montage.jl")
include("process/avg.jl")
include("process/avg_combine.jl")
include("process/fconv.jl")
include("process/filter.jl")
include("process/filter_g.jl")
include("process/filter_mavg.jl")
include("process/filter_mmed.jl")
include("process/filter_poly.jl")
include("process/filter_sg.jl")
include("process/firls.jl")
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
include("process/zapline.jl")
include("process/cleanline.jl")
include("process/resample.jl")
include("process/smooth.jl")
include("process/ssp.jl")
include("process/standardize.jl")
include("process/taper.jl")
include("process/tconv.jl")
include("process/wbp.jl")

# stats
include("stats/bootstrap.jl")
include("stats/ci.jl")
include("stats/correlation.jl")
include("stats/crit.jl")
include("stats/descriptive.jl")
include("stats/effect_size.jl")
include("stats/linreg.jl")
include("stats/make_table.jl")
include("stats/mass.jl")
include("stats/mass_factorial.jl")
include("stats/mass_perm.jl")
include("stats/misc.jl")
include("stats/outliers.jl")
include("stats/p.jl")
include("stats/pca.jl")
include("stats/random_forest.jl")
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
include("analyze/cfc.jl")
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
include("analyze/approximate_entropy.jl")
include("analyze/multiscale_entropy.jl")
include("analyze/permutation_entropy.jl")
include("analyze/spectral_entropy.jl")
include("analyze/envelopes.jl")
include("analyze/erop.jl")
include("analyze/eros.jl")
include("analyze/erds.jl")
include("analyze/avg.jl")
include("analyze/avg_quality.jl")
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
include("analyze/std.jl")
include("analyze/sumsim.jl")
include("analyze/sym_idx.jl")
include("analyze/tkeo.jl")
include("analyze/total_power.jl")
include("analyze/transfer_entropy.jl")
include("analyze/tpt.jl")
include("analyze/transform.jl")
include("analyze/vartest.jl")
include("analyze/xcor.jl")
include("analyze/xcov.jl")
include("analyze/zip.jl")

# plots
include("plots/cairo.jl")
include("plots/misc.jl")
include("plots/plot_types.jl")
include("plots/plot_topo_grid.jl")
include("plots/plot_obj.jl")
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
include("plots/plot_phase.jl")
include("plots/plot_pac.jl")
include("plots/plot_tf.jl")
include("plots/plot_erds.jl")
include("plots/plot_dipole.jl")
include("plots/plot_slices.jl")
include("plots/plot_surface.jl")
include("plots/plot_model.jl")
include("plots/plot_results.jl")
include("plots/plot_stc.jl")
include("plots/plot_topo3d.jl")
include("plots/plot_volume.jl")
include("plots/plot_avg.jl")
include("plots/plot_markers.jl")
include("plots/plot_phs.jl")
include("plots/plot_psd.jl")
include("plots/plot_spectrogram.jl")
include("plots/plot_study.jl")
include("plots/plot.jl")
include("plots/plot_signal_cont1.jl")
include("plots/plot_signal_cont2.jl")
include("plots/plot_signal_ep1.jl")
include("plots/plot_signal_ep2.jl")

# recorder
include("recorder/recorder.jl")
include("recorder/eda.jl")

# tester
include("tester/avh.jl")
include("tester/ftt.jl")
include("tester/tpt.jl")
include("tester/test_run.jl")
include("tester/test_window.jl")
include("tester/test_load.jl")
include("tester/test_gamma.jl")
include("tester/test_stimulus.jl")
include("tester/test_sound.jl")
include("tester/test_controls.jl")

# stimulation
include("stimulation/ect.jl")
include("stimulation/nibs.jl")
include("stimulation/simnibs.jl")
include("stimulation/tes_dose.jl")

# modeling
include("model/whitener.jl")
include("model/inverse.jl")
include("model/dipole_fit.jl")
include("model/bem.jl")
include("model/forward.jl")
include("model/freesurfer.jl")
include("model/efield.jl")
include("model/nibs_model.jl")

# study (group-level analysis)
include("study/study.jl")
include("study/save_load.jl")
include("study/apply.jl")
include("study/preprocess.jl")
include("study/fc.jl")
include("study/measure.jl")
include("study/average.jl")
include("study/stats.jl")
include("study/avg_measures.jl")
include("study/avg_quality.jl")

# old names of renamed functions: kept for one minor release, not loaded from the version in the name
# of the file on ("-": including its -dev version); create_release.sh of that version deletes
# the file, its line below and its tests (test/deprecated_until_*.jl)
_VER < v"0.30-" && include("deprecated/until_0.30.jl")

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
    _info("NeuroAnalyzer v$(NA._VER)")
    _info("NeuroAnalyzer path: $(NA._PATH)")
    _info("Preferences")
    _info("  Progress bar: $progress_bar")
    _info("  Verbose: $verbose")
    _info("  Colors: $colors")
    _info("  Exclude bad channels: $exclude_bad_channels")
    _info("  Exclude bad segments: $exclude_bad_segments")
    _info("System info")
    _info("  OS: $(_sys_os())")
    _info("  CPU: $(_sys_cpu())")
    _info("  GPU: $(_sys_gpu())")
    _info("  Free memory: $(round(Sys.free_memory() / 2^20, digits = 1)) MB")
    _info("  Threads: $(Threads.nthreads()) (CPU threads: $(Sys.CPU_THREADS))")

    # set package options
    # FFTW: one thread - most transforms are small (Welch / STFT segments, wavelets) and many run
    # inside Julia-threaded loops; multi-threaded FFTW makes them ~100× slower (thread overhead and
    # oversubscription), and large single transforms gain nothing
    FFTW.set_num_threads(1)
    _info("  FFTW Threads: 1")
    # Makie: CairoMakie, loaded for `plot_save()`, makes itself the active backend
    GLMakie.activate!()
    # BLAS: at most 8 threads (see internal/blas.jl)
    _blas_init()
    _info("  BLAS Threads: $(BLAS.get_num_threads())")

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
