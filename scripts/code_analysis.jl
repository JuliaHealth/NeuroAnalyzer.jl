#!/usr/bin/env julia

# Code analysis run before every stable release (create_release.sh):
# - Aqua quality checks: a failure stops the release
# - JET static analysis: report only (many reports are not errors), saved to jet_report.txt
# - the test suite: a failure stops the release
# - code coverage of the tests: report only, the summary is printed, coverage of each file is saved
#   to coverage_report.txt
#
# Aqua, JET and CoverageTools are used from the default (global) environment; they are installed there
# if missing.

using Logging
using Pkg
using Printf
# before NeuroAnalyzer.jl is activated: these packages are not its dependencies
missing_pkgs =
    filter(p -> isnothing(Base.find_package(p)), ["Aqua", "CoverageTools", "JET"])
if !isempty(missing_pkgs)
    @info "Installing missing packages: $(join(missing_pkgs, ", "))"
    Pkg.add(missing_pkgs)
end
# NeuroAnalyzer.jl is the parent folder of this script
Pkg.activate(dirname(@__DIR__))
Pkg.instantiate()
# test the release with the newest compatible dependencies
Pkg.update()

using Aqua
using CoverageTools
using JET
using NeuroAnalyzer

@info "Running NeuroAnalyzer Aqua code analysis.."

# methods that deliberately extend functions of Base / StatsBase for Base types:
# - `cis(x::AbstractVector)` (confidence interval of SD)
# - `summary(x1, x2, xs...)` (multi-group summary)
# - `zscore(x::Real, m, sd)` (z-score of a single value)
Aqua.test_all(
    NeuroAnalyzer;
    piracies = (treat_as_own = [Base.cis,
        Base.summary,
        NeuroAnalyzer.zscore],),
)

@info "Running NeuroAnalyzer JET code analysis.."

# the report of a whole package is long: it is saved to a file (ignored by git) for review
jet_report = JET.report_package(
    NeuroAnalyzer;
    target_modules = (NeuroAnalyzer,),
    toplevel_logger = nothing,
)
jet_file = joinpath(dirname(@__DIR__), "jet_report.txt")
open(io -> show(io, MIME"text/plain"(), jet_report), jet_file, "w")
@info "JET: $(length(JET.get_reports(jet_report))) possible error(s), see $jet_file"

@info "Running NeuroAnalyzer tests.."

# the *.cov files are written next to the source files (src/, test/, plugins/) by each process of
# the tests
function clean_coverage(na_dir::String)
    with_logger(ConsoleLogger(stderr, Logging.Warn)) do # one message per file otherwise
        return clean_folder(na_dir)
    end
    return nothing
end

function report_coverage(na_dir::String)
    src_dir = joinpath(na_dir, "src")
    coverage = with_logger(ConsoleLogger(stderr, Logging.Warn)) do
        return process_folder(src_dir)
    end
    percent(covered, total) = total == 0 ? 100.0 : 100 * covered / total
    row(name, (covered, total)) =
        @sprintf("%6.1f%%  %6d / %6d  %s", percent(covered, total), covered, total, name)

    # files without any code to run (e.g. constants only) are not reported
    files = [(relpath(fc.filename, src_dir), get_summary(fc)) for fc in coverage]
    filter!(f -> f[2][2] > 0, files)
    sort!(files; by = f -> (percent(f[2]...), f[1]))

    # subfolders of src/
    folders = Dict{String, Tuple{Int, Int}}()
    for (file, lines) in files
        folder = length(splitpath(file)) > 1 ? first(splitpath(file)) * "/" : "(src)"
        folders[folder] = get(folders, folder, (0, 0)) .+ lines
    end

    summary_rows = [
        "Coverage    covered / lines",
        [row(folder, folders[folder]) for folder in sort!(collect(keys(folders)))]...,
        row("TOTAL", get_summary(coverage)),
    ]
    file_rows = [row(file, lines) for (file, lines) in files]

    coverage_file = joinpath(na_dir, "coverage_report.txt")
    write(
        coverage_file,
        join([summary_rows; ""; "Files, the least covered first:"; file_rows], "\n"),
        "\n",
    )
    println(join(summary_rows, "\n"))
    @info "Coverage of each file: $coverage_file"
    return nothing
end

na_dir = dirname(@__DIR__)
# files left by an interrupted run would be added to the results
clean_coverage(na_dir)
try
    Pkg.test(; coverage = true)
    report_coverage(na_dir)
finally
    clean_coverage(na_dir)
end

@info "Done."
