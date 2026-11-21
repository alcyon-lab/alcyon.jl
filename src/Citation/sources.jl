# Citations in source files, two scanners:
#  - in Julia source files: every `cite("…")` call of a file, with the function and the
#    module(s) that enclose it, found by parsing the code. Written for the documentation (2026):
#    docs/make.jl scans src/ with it to generate the "Citations by function" page and the
#    bibliography.
#  - in a file of any language, by the line regex `__citation_regex`: `cite_from_file`,
#    `replace_queries` (Abdullah Küsgülü; in the module file until the concept-placement pass,
#    2026).
# Part of alcyon.Citation (module file src/Citation/Citation.jl).

export SourceCitation, citations_in_file, citations_in_directory, citation_keys

"""
    SourceCitation

A `cite("key")` call found in a Julia source file: the `key` (a query, or a `DBLP:…` or
`arXiv:…` bib key), the `file`, the `line`, the name of the enclosing function (`func`;
`nothing` when the call is not inside a function) and the names of the `module`s declared in
the file around it, outermost first (empty for a topic file whose module is declared
elsewhere).
"""
struct SourceCitation
    key::String
    file::String
    line::Int
    func::Union{Nothing,String}
    modules::Vector{String}
end

"""
    citations_in_file(path) -> Vector{SourceCitation}

Parse the Julia file `path` (`Meta.parseall`) and return every `cite("…")` call with a string
literal argument (also qualified, `Citation.cite("…")`), each with its enclosing function
(long and short form, functors `(p::T)(x) = …`, qualified names `M.f(x) = …`) and module chain.
Calls inside strings and docstrings are not citations.
"""
function citations_in_file(path::AbstractString)
    ex = Meta.parseall(read(path, String); filename = String(path))
    out = SourceCitation[]
    _walk_citations!(out, ex, String(path), Ref(0), nothing, String[])
    return out
end

function _walk_citations!(out, ex, file, line, func, mods)
    if ex isa LineNumberNode
        line[] = ex.line
    elseif ex isa Expr
        if ex.head === :module
            _walk_citations!(out, ex.args[3], file, line, func, vcat(mods, string(ex.args[2])))
            return
        elseif ex.head === :function || (ex.head === :(=) && _is_function_signature(ex.args[1]))
            name = _function_name(ex.args[1])
            for a in ex.args[2:end]
                _walk_citations!(out, a, file, line, name === nothing ? func : name, mods)
            end
            return
        elseif ex.head === :call && _is_cite(ex.args[1]) && length(ex.args) == 2 &&
               ex.args[2] isa AbstractString
            push!(out, SourceCitation(String(ex.args[2]), file, line[], func, copy(mods)))
            return
        end
        for a in ex.args
            _walk_citations!(out, a, file, line, func, mods)
        end
    end
    return
end

_is_cite(s) = s === :cite
_is_cite(ex::Expr) = ex.head === :. && length(ex.args) == 2 && ex.args[2] isa QuoteNode &&
                     ex.args[2].value === :cite

# the left-hand side of `=` is a function signature when a :call sits under :where / :(::)
_is_function_signature(ex) = false
function _is_function_signature(ex::Expr)
    ex.head === :call && return true
    ex.head in (:where, :(::)) && return _is_function_signature(ex.args[1])
    return false
end

"the name of the function defined by a signature, or `nothing` (anonymous functions)"
_function_name(s::Symbol) = string(s)
_function_name(x) = nothing
function _function_name(ex::Expr)
    ex.head in (:where, :(::)) && return _function_name(ex.args[1])
    ex.head === :call && return _callee_name(ex.args[1])
    return nothing
end
_callee_name(s::Symbol) = string(s)
_callee_name(x) = nothing
function _callee_name(ex::Expr)
    if ex.head === :. && length(ex.args) == 2 && ex.args[2] isa QuoteNode
        m = _callee_name(ex.args[1])
        return m === nothing ? string(ex.args[2].value) : m * "." * string(ex.args[2].value)
    end
    ex.head === :curly && return _callee_name(ex.args[1])
    ex.head === :(::) && return _callee_name(ex.args[end])    # functor (p::T)(x…): the type T
    ex.head === :where && return _callee_name(ex.args[1])
    return nothing
end

"""
    citations_in_directory(dir; exclude = ("test", "scripts", "benchmarks", "data_generators", "archive"))

[`citations_in_file`](@ref) of every `*.jl` file under `dir` (sorted by path), skipping the
folders named in `exclude` (by default folders of code that is never loaded, and tests). The
documentation of alcyon scans `src/` (the layout restructure of 2026 moved tests, scripts and
benchmarks out of the module folders into test/, scripts/, benchmarks/; the default `exclude`
still skips such folders in other trees).
"""
function citations_in_directory(dir::AbstractString;
                                exclude = ("test", "scripts", "benchmarks", "data_generators", "archive"))
    out = SourceCitation[]
    for (root, dirs, files) in walkdir(dir)
        filter!(d -> !(d in exclude), dirs)
        sort!(dirs)
        for f in sort(files)
            endswith(f, ".jl") && append!(out, citations_in_file(joinpath(root, f)))
        end
    end
    return out
end

"""    citation_keys(citations) -> Vector{String}   the distinct keys of a list of `SourceCitation`s, sorted"""
citation_keys(cs::AbstractVector{SourceCitation}) = sort!(unique([c.key for c in cs]))

# ---------------------------------------------------------------------------------------------
# from src/Citation/Citation.jl (cite_from_file, replace_queries, __citation_regex;
# concept-placement pass, 2026), original author Abdullah Küsgülü: citations in a source file
# of any language, by line regex

# `cite("...")` not preceded by an identifier character, so `recite("x")` is not a
# citation (fixed 2026: the old pattern r"cite[(\"]+([^\"]*)[\")]*" had no boundary).
const __citation_regex = r"(?<![A-Za-z0-9_!])cite\(\s*\"([^\"]*)\"\s*\)"

""" Search the file in given path for `cite("key")` pattern. Record matched keys
if the citations are enabled. """
function cite_from_file(filename::String)
    lines = readlines(filename)
    for line in lines
        # every cite(...) on the line, not only the first (fixed 2026, was `match`)
        for m in eachmatch(__citation_regex, line)
            cite(m.captures[1])
        end
    end
end

""" Replace queries with bibkeys in the given file. Save the replaced file in the 
same directory with the name `filename_cited.ext` if `overwrite` isn't specified
as true. 
# Examples
* Save without overwriting
```julia
@enable_citations
cite_from_file(filepath)
resolve_queries()
replace_queries(filepath)
```
* Overwrite the file with replaced queries
```julia
@enable_citations
cite_from_file(filepath)
resolve_queries()
replace_queries(filepath, true)
```

You can also use keys of previously recorded and resolved queries in the system to
replace queries in the given file if there are any matches.  
"""
function replace_queries(filename::String, overwrite::Bool=false)
    lines = readlines(filename)
    split_name = splitext(filename)
    output_file = overwrite ? filename : split_name[1] * "_cited" * split_name[2]
    open(output_file, "w") do out
        for line in lines
            # replace each cite(...) by its own key (fixed 2026: previously every cite on
            # a line was replaced by the key of the first one). Unknown queries throw KeyError.
            line = replace(line, __citation_regex => function (c)
                key = __citation_list[match(__citation_regex, c)[1]]
                key == "" ? c : "cite(\"$key\")"
            end)
            println(out, line)
        end
    end
end
