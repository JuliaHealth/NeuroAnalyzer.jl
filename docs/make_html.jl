@info "Generating HTML documentation"

using Pkg
@info "Activating packages..."
# the code of this checkout
Pkg.develop(; path = dirname(@__DIR__))
Pkg.add("Documenter")
Pkg.instantiate()
using Documenter
using NeuroAnalyzer

const DEVEL = !isempty(pkgversion(NeuroAnalyzer).prerelease)

makedocs(; sitename = DEVEL ? "NeuroAnalyzer.jl (devel)" : "NeuroAnalyzer.jl",
    modules = [NeuroAnalyzer],
    authors = "Adam Wysokiński",
    linkcheck = false,
    remotes = nothing,
    warnonly = true,
    clean = true,
    format = Documenter.HTML(; size_threshold = 268435456))
