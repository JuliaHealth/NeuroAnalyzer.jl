@info "Generating HTML documentation"

using Pkg
@info "Activating packages..."
Pkg.instantiate()
using Documenter
# the docstrings of this checkout (the package is not loaded, its dependencies are not needed)
include("docstrings.jl")

const DEVEL = !isempty(VERSION_NA.prerelease)

makedocs(; sitename = DEVEL ? "NeuroAnalyzer.jl (devel)" : "NeuroAnalyzer.jl",
    modules = [NeuroAnalyzer],
    authors = "Adam Wysokiński",
    linkcheck = false,
    remotes = nothing,
    warnonly = true,
    clean = true,
    format = Documenter.HTML(; size_threshold = 268435456))
