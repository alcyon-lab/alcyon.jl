# Citations in Julia source files: every `cite("…")` call of a file, with the function and the
# module(s) that enclose it, found by parsing the code (not by the line regex of
# `cite_from_file`, which is for any language). Part of alcyon.Citation (module file
# packages/Citation/Citation.jl). Written for the documentation (2026): doc/make.jl scans
# packages/ with it to generate the "Citations by function" page and the bibliography.

export SourceCitation, citations_in_file, citations_in_directory, citation_keys, dblp_key

"""
    SourceCitation

A `cite("key")` call found in a Julia source file: the `key` (a query or a `DBLP:…` bib key),
the `file`, the `line`, the name of the enclosing function (`func`; `nothing` when the call is
not inside a function) and the names of the `module`s declared in the file around it, outermost
first (empty for a topic file whose module is declared elsewhere).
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
folders named in `exclude` (by default the folders of the alcyon layout whose code is never
loaded, and the tests).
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

"""    dblp_key(key) -- the DBLP record key of a `"DBLP:…"` citation key (`"journals/cacm/Kernighan73"`), or `nothing` for a query"""
dblp_key(key::AbstractString) = startswith(key, "DBLP:") ? String(key[6:end]) : nothing
