# alcyon.Citation (packages/Citation): cite your code inside your code (DBLP). Module file.
# Author: Abdullah Küsgülü (also as akusgulu), the `citation-project` branch of
# https://gitlab.com/alcyon-lab/alcyon.jl (2021–2023; src/Citation.jl). Subpackage of alcyon
# since the merge (packages/Citation/src/Citation.jl), on the standard layout
# (packages/Citation/Citation.jl, git mv) since consolidation step 5 (2026). Its logic is
# unchanged here; three bugs were fixed in commit badc784e. Tests: test/runtests.jl.
# This file keeps the recording API (cite, @enable_citations, @disable_citations,
# resolve_queries, export_citations, find_citation); the topic files (split off in the
# concept-placement pass, 2026):
#   dblp.jl      the DBLP client (search, BibTeX records, the SPARQL fallback of the
#                documentation build, the "DBLP:" keys)
#   sources.jl   citations in source files: by line regex for any language (cite_from_file,
#                replace_queries) and by parsing Julia files, with the enclosing function (for
#                the documentation, doc/make.jl; 2026)
"""
A module to help you cite your code `inside` your code. 
Currently only uses DBLP as the citation source.

# Examples
* Citing a program written in Julia
```julia
function f()
    cite("zafeirakis polyhedral")
    # Implementation
end

function g()
    # Implementation

    # Some part taken from a publication
    cite("DBLP:journals/cacm/Kernighan73")
    
    # Implementation ctd.
end

julia > using alcyon
julia > using alcyon.Citation
julia > @enable_citations
julia > f()
julia > g()
julia > resolve_queries()
# Export with
julia > open("citations.bib", "w") do out export_citations(out) end
# or 
julia > export_citations(stdout) # pipe somewhere
```
* Citing a program written in any language by parsing the source code
```c
/*file.c*/
void f(){
    /* cite("zafeirakis polyhedral") */
    # Implementation
}

void g(){
    # Implementation 
    
    # Some part taken from a publication 
    /* cite("DBLP:journals/cacm/Kernighan73") */
    
    # Implementation ctd.
}

julia > using alcyon
julia > using alcyon.Citation
julia > @enable_citations
julia > cite_from_file("file.c")
julia > resolve_queries()
# Export with
julia > open("citations.bib", "w") do out export_citations(out) end
# or 
julia > export_citations(stdout) # pipe somewhere
```
"""
module Citation

using HTTP
using JSON

export @enable_citations, @disable_citations
export cite, resolve_queries, export_citations, cite_from_file, replace_queries

"Cite a source using query or bib key if citations are enabled."
function cite(key_or_query::Union{String,SubString{String}}) end

"Enable recording citations with [`Citation.cite`](@ref)."
macro enable_citations()
    @eval cite(key_or_query::Union{String,SubString{String}}) = begin
        push!(__citation_list, key_or_query => "")
    end
end

"Disable recording citations with [`Citation.cite`](@ref)."
macro disable_citations()
    @eval cite(key_or_query::Union{String,SubString{String}}) = nothing
end

"""Resolve recorded queries by matching them with corresponding 
bibkeys chosen from a list of publications."""
function resolve_queries()
    for (key, v) in __citation_list
        if _is_query(key)
            bibkey = dblp_query(key)
            __citation_list[key] = "DBLP:" * bibkey
        end
    end
end

""" Export a list of bib entries using the recorded citations 
to the given IO source. If you have any queries, resolve them with
[`Citation.resolve_queries`](@ref)  
"""
function export_citations(out::IO)
    for (key, v) in __citation_list
        print(out, find_citation(key))
    end
end

__citation_list = Dict{String,String}()

# a citation is a query (to be resolved) or a bib key "SOURCE:key" (concept-placement pass,
# 2026: the test shared by resolve_queries and find_citation, which split on ":" each)
_is_query(citation::AbstractString) = !occursin(':', citation)

# the bib entry of a recorded citation: a query through the key it was resolved to, a "DBLP:"
# key from DBLP (dblp_key, dblp.jl); `nothing` for keys of other sources
function find_citation(citation::String)
    _is_query(citation) && return find_citation(__citation_list[citation])
    key = dblp_key(citation)
    return key === nothing ? nothing : dblp_bib_record(key)
end

include("dblp.jl")      # the DBLP client
include("sources.jl")   # citations in source files: by line regex (any language), by parsing (Julia)
end #end of module