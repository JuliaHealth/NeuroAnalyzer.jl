# Generate the body of docs/src/index.md: one `@docs` block per source directory.
#
# Entries are taken from the docstrings in the source files (see docstrings.jl: the package is not
# loaded), so the list contains only:
# - functions of the files included in NeuroAnalyzer.jl,
# - public functions: exported by NeuroAnalyzer, or NeuroAnalyzer methods added to functions of
#   Base and other packages (e.g. `Base.size(obj)`, `StatsBase.zscore(x, m, sd)`),
# - documented functions.
# Private functions (`_*`, or not exported) and plugin functions are left out.
#
# usage: julia template.jl src/index.md   (appends to the file)

length(ARGS) == 1 || error("usage: julia template.jl <output file>")
const OUT = ARGS[1]

include("docstrings.jl")

const NA = NeuroAnalyzer

# section title => source directory (in this order)
const SECTIONS = [
    "Setup" => "setup",
    "Utils" => "utils",
    "Stats" => "stats",
    "IO" => "io",
    "Edit" => "edit",
    "Process" => "process",
    "Locs" => "locs",
    "Analyze" => "analyze",
    "Model" => "model",
    "Study" => "study",
    "Plot" => "plots",
    "Recorder" => "recorder",
    "Stimulation" => "stimulation",
    "Tester" => "tester",
    "Deprecated" => "deprecated",
]

# source directory of a docstring (nothing if it is not in src/, e.g. a plugin)
function _doc_dir(d::Base.Docs.DocStr)::Union{Nothing, String}
    path = get(d.data, :path, nothing)
    path isa AbstractString || return nothing
    rel = relpath(normpath(path), SRC)
    startswith(rel, "..") && return nothing
    parts = splitpath(rel)
    return length(parts) > 1 ? parts[1] : nothing
end

_ispublic(b::Base.Docs.Binding)::Bool =
    !startswith(string(b.var), "_") && (b.var in EXPORTED || b.var in EXTENDED)

entries = Dict(dir => Set{String}() for (_, dir) in SECTIONS)
for (b, multidoc) in Base.Docs.meta(NA)
    _ispublic(b) || continue
    # one section per function: that of its first docstring
    dirs = filter(!isnothing, [_doc_dir(multidoc.docs[sig]) for sig in multidoc.order])
    isempty(dirs) && continue
    haskey(entries, dirs[1]) ||
        error(
            "$(b.var) is not in the documentation: add the folder src/$(dirs[1]) to SECTIONS",
        )
    push!(entries[dirs[1]], "NeuroAnalyzer.$(b.var)")
end

# exported NeuroAnalyzer functions without a docstring are missing from the documentation
# (functions of other packages that are only re-exported, e.g. `sem`, have no docs here)
for n in sort(collect(intersect(EXPORTED, DEFINED)))
    haskey(Base.Docs.meta(NA), Base.Docs.Binding(NA, n)) ||
        @warn "Exported function without a docstring (not in the documentation): $n"
end

open(OUT, "a") do io
    println(io, "# NeuroAnalyzer.jl documentation")
    println(io)
    if isempty(VERSION_NA.prerelease)
        println(
            io,
            "Stable version: $VERSION_NA. See also the [development version](https://neuroanalyzer.org/docs/devel/) and the [NeuroAnalyzer website](https://neuroanalyzer.org/).",
        )
    else
        println(
            io,
            "**Development version: $VERSION_NA.** See also the [stable version](https://neuroanalyzer.org/docs/) and the [NeuroAnalyzer website](https://neuroanalyzer.org/).",
        )
    end
    println(io)
    println(
        io,
        "This documentation has been generated using [Documenter.jl](https://juliadocs.github.io/Documenter.jl/stable/).",
    )
    for (idx, (title, dir)) in enumerate(SECTIONS)
        isempty(entries[dir]) && continue
        idx > 1 && (println(io); println(io, "---"))
        println(io)
        println(io, "## $title")
        println(io)
        println(io, "```@docs")
        foreach(e -> println(io, e), sort(collect(entries[dir])))
        println(io, "```")
    end
end
