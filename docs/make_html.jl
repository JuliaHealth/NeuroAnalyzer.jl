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
    # internal functions are not in the documentation; missing public ones: see template.jl
    checkdocs = :none,
    clean = true,
    # one large page; custom.css: width of the page, banner for the light and dark themes
    format = Documenter.HTML(;
        assets = ["assets/custom.css"],
        size_threshold = 268435456,
        size_threshold_warn = 268435456,
        search_size_threshold_warn = 268435456,
        repolink = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl",
        edit_link = nothing))
