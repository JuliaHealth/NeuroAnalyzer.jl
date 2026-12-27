# Docstrings of NeuroAnalyzer without loading the package.
#
# Loading NeuroAnalyzer requires all its dependencies (hundreds of packages, compiled for many
# minutes in the CI). The reference needs only the docstrings, so they are read from the source
# files: this file creates a module `NeuroAnalyzer` with the same function names, without methods,
# and attaches the docstrings to them. Included by template.jl and make_html.jl.
#
# Docstrings may contain values of constants of NeuroAnalyzer (`$_TPT_FS`) and expressions of
# constants and functions of Base; anything else is an error here.

# a module of the top level, as a package (otherwise its name is Main.NeuroAnalyzer)
const NeuroAnalyzer = Core.eval(Base.__toplevel__, :(module NeuroAnalyzer end))

const ROOT = dirname(@__DIR__)
const SRC = joinpath(ROOT, "src")
const VERSION_NA = VersionNumber(
    match(r"^version\s*=\s*\"([^\"]+)\""m, read(joinpath(ROOT, "Project.toml"), String))[1],
)

# functions defined in src/ (also without a docstring) and those that extend another package
# (`Base.size(obj)`, or `import Base: filter`), which are public without being exported
const DEFINED = Set{Symbol}()
const EXTENDED = Set{Symbol}()
# functions imported with `import Package: name` => package
const IMPORTED = Dict{Symbol, Symbol}()
const EXPORTED = Set{Symbol}()
# constants of NeuroAnalyzer (not evaluated), used in the docstrings
const CONSTANTS = Dict{Symbol, Any}()

# name of the function defined by an expression: `foo` or `Base.foo` (nothing: not a function)
function _name(ex)::Union{Nothing, Symbol, Expr}
    ex isa Expr || return nothing
    if ex.head in (:function, :(=))
        s = ex.args[1]
        while s isa Expr && s.head in (:where, :(::))
            s = s.args[1]
        end
        s isa Expr && s.head === :call ||
            return s isa Symbol && ex.head === :function ? s : nothing
        n = s.args[1]
        n isa Expr && n.head === :curly && (n = n.args[1])
        return n isa Symbol || (n isa Expr && n.head === :.) ? n : nothing
    end
    # e.g. `@inline function foo() ... end`
    ex.head === :macrocall && return _name(ex.args[end])
    return nothing
end

_isdoc(ex::Expr)::Bool =
    ex.head === :macrocall &&
    ex.args[1] in (GlobalRef(Core, Symbol("@doc")), Symbol("@doc"))

function _define(ex)::Union{Nothing, Symbol}
    n = _name(ex)
    isnothing(n) && return nothing
    v = n isa Symbol ? n : n.args[2].value
    v isa Symbol || return nothing
    # package of an extended function
    pkg = n isa Expr ? n.args[1] : get(IMPORTED, v, :NeuroAnalyzer)
    pkg in (:NA, :NeuroAnalyzer) || push!(EXTENDED, v)
    if !(v in DEFINED)
        push!(DEFINED, v)
        # functions of Base are extended also here, the other ones are created
        if pkg === :Base
            Core.eval(NeuroAnalyzer, :(import Base: $v))
        else
            Core.eval(NeuroAnalyzer, :(function $v end))
        end
    end
    return v
end

# expression with the constants of NeuroAnalyzer replaced by their values
_value(ex) =
    if ex isa Symbol
        haskey(CONSTANTS, ex) ? Core.eval(Main, _value(CONSTANTS[ex])) : ex
    elseif ex isa Expr
        Expr(ex.head, map(_value, ex.args)...)
    else
        ex
    end

function _text(ex, where::String)::String
    ex isa String && return ex
    try
        return Core.eval(Main, _value(ex))
    catch e
        error(
            "The docstring in $where cannot be read without NeuroAnalyzer: $(sprint(showerror, e))",
        )
    end
end

function _read_expr(ex, file::String)::Nothing
    ex isa Expr || return nothing
    if ex.head === :export
        union!(EXPORTED, ex.args)
        Core.eval(NeuroAnalyzer, ex)
    elseif ex.head === :import && ex.args[1].head === :(:)
        pkg = last(ex.args[1].args[1].args)
        foreach(e -> IMPORTED[last(e.args)] = pkg, ex.args[1].args[2:end])
    elseif ex.head === :&& && ex.args[2] isa Expr && ex.args[2].head === :call
        # `_VER < v"0.28-" && include(...)`
        ex.args[2].args[1] === :include && Core.eval(Main, _value(ex.args[1])) &&
            _read_expr(ex.args[2], file)
    elseif ex.head === :call && ex.args[1] === :include && ex.args[2] isa String
        _read_file(joinpath(dirname(file), ex.args[2]))
    elseif _isdoc(ex)
        line, text = ex.args[2], ex.args[3]
        v = _define(ex.args[4])
        isnothing(v) && return nothing
        text = _text(text, "$file:$(line.line)")
        # each docstring of a function needs its own signature
        b = Base.Docs.Binding(NeuroAnalyzer, v)
        m = get(Base.Docs.meta(NeuroAnalyzer), b, nothing)
        k = isnothing(m) ? 1 : length(m.order) + 1
        d = Dict{Symbol, Any}(
            :path => file,
            :linenumber => line.line,
            :module => NeuroAnalyzer,
        )
        Base.Docs.doc!(NeuroAnalyzer, b, Base.Docs.docstr(text, d), Tuple{Val{k}})
    elseif ex.head === :const && ex.args[1] isa Expr && ex.args[1].head === :(=)
        n, x = ex.args[1].args
        n isa Expr && n.head === :(::) && (n = n.args[1])
        n isa Symbol && (CONSTANTS[n] = x)
    elseif ex.head in (:toplevel, :block, :module, :if)
        foreach(e -> _read_expr(e, file), ex.args)
    else
        _define(ex)
    end
    return nothing
end

function _read_file(file::String)::Nothing
    # modules of other authors
    startswith(relpath(file, SRC), "deps") && return nothing
    ex = Meta.parseall(read(file, String); filename = file)
    foreach(e -> _read_expr(e, file), ex.args)
    return nothing
end

_read_file(joinpath(SRC, "NeuroAnalyzer.jl"))
