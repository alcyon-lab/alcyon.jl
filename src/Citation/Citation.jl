# alcyon.Citation (src/Citation): cite your code inside your code (DBLP, arXiv). Module file.
# Author: Abdullah Küsgülü (also as akusgulu), the `citation-project` branch of
# https://gitlab.com/alcyon-lab/alcyon.jl (2021–2023; src/Citation.jl). Subpackage of alcyon
# since the merge (packages/Citation/src/Citation.jl), on the standard layout
# (src/Citation/Citation.jl, git mv) since consolidation step 5 (2026). Its logic is
# unchanged here; three bugs were fixed in commit badc784e. Tests: test/runtests.jl.
# This file keeps the recording API (cite, @enable_citations, @disable_citations,
# resolve_queries, export_citations, find_citation) and the sources of bib keys
# (citation_source, bibtex_entry; 2026); the topic files (split off in the concept-placement
# pass, 2026):
#   dblp.jl      the DBLP client (search, BibTeX records, the SPARQL fallback of the
#                documentation build, the "DBLP:" keys)
#   arxiv.jl     the arXiv client (the "arXiv:" keys, BibTeX entries from arXiv's API; 2026)
#   sources.jl   citations in source files: by line regex for any language (cite_from_file,
#                replace_queries) and by parsing Julia files, with the enclosing function (for
#                the documentation, docs/make.jl; 2026)
"""
A module to help you cite your code `inside` your code. 
A citation is a query, resolved through DBLP, or a bib key of one of the citation sources:
`"DBLP:…"` (a DBLP record key) or `"arXiv:…"` (an arXiv identifier).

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

function h()
    cite("arXiv:1501.07773")      # a preprint, by its arXiv identifier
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
bibkeys chosen from a list of publications. A query for which DBLP gives no key (no hit, or
the search is not reachable) is skipped with a warning and stays unresolved."""
function resolve_queries()
    for (key, v) in __citation_list
        if _is_query(key)
            bibkey = dblp_query(key)
            # fixed 2026 (review): a query without a DBLP key stopped the loop with a MethodError
            # ("DBLP:" * nothing), leaving the remaining queries unresolved
            if bibkey === nothing
                @warn "Citation query not resolved (DBLP gave no key), skipped: $(key)"
            else
                __citation_list[key] = "DBLP:" * bibkey
            end
        end
    end
end

""" Export a list of bib entries using the recorded citations 
to the given IO source. If you have any queries, resolve them with
[`Citation.resolve_queries`](@ref); unresolved queries are skipped with a warning.
"""
function export_citations(out::IO)
    for (key, v) in __citation_list
        # fixed 2026 (review): an unresolved query raised a KeyError (find_citation(""))
        if _is_query(key) && isempty(v)
            @warn "Citation query not resolved (see resolve_queries), skipped: $(key)"
            continue
        end
        print(out, find_citation(key))
    end
end

__citation_list = Dict{String,String}()

# a citation is a query (to be resolved) or a bib key "SOURCE:key" (concept-placement pass,
# 2026: the test shared by resolve_queries and find_citation, which split on ":" each)
_is_query(citation::AbstractString) = !occursin(':', citation)

# the bib entry of a recorded citation: a query through the key it was resolved to, a "DBLP:"
# key from DBLP (dblp_key, dblp.jl), an "arXiv:" key from arXiv (arxiv_key, arxiv.jl; 2026);
# `nothing` for keys of other sources and for queries that are not resolved (2026, review: was a
# KeyError on the empty key of an unresolved query)
function find_citation(citation::String)
    if _is_query(citation)
        resolved = get(__citation_list, citation, "")
        return isempty(resolved) ? nothing : find_citation(resolved)
    end
    key = dblp_key(citation)
    key === nothing || return dblp_bib_record(key)
    id = arxiv_key(citation)
    return id === nothing ? nothing : arxiv_bib_record(id)
end

# ---------------------------------------------------------------------------------------------
# the citation sources, by the prefix of the bib key (2026, for the documentation build,
# docs/citations.jl; Zafeirakis Zafeirakopoulos)

"""
    citation_source(key) -> Symbol or nothing

The source of a citation key, by its prefix: `:DBLP` for `"DBLP:…"` ([`dblp_key`](@ref)),
`:arXiv` for `"arXiv:…"` with a well-formed arXiv identifier ([`arxiv_key`](@ref)); `nothing`
for a query or a key of another source.
"""
function citation_source(key::AbstractString)
    dblp_key(key) === nothing || return :DBLP
    arxiv_key(key) === nothing || return :arXiv
    return nothing
end

"""
    bibtex_entry(key) -> String or nothing

The BibTeX entry, under the citation key `key` itself, of a bib key of any source: a `"DBLP:…"`
key through [`fetch_bibtex`](@ref) (DBLP's export, or the dblp knowledge graph), an
`"arXiv:…"` key through [`arxiv_bib_record`](@ref) (arXiv's API). `nothing` for a query, a key
of another source, or when the source is not reachable. Used by the documentation build to
keep `docs/src/refs.bib` up to date.
"""
function bibtex_entry(key::AbstractString)
    rec = dblp_key(key)
    rec === nothing || return fetch_bibtex(rec)
    id = arxiv_key(key)
    id === nothing || return arxiv_bib_record(id)
    return nothing
end

include("dblp.jl")      # the DBLP client
include("arxiv.jl")     # the arXiv client
include("sources.jl")   # citations in source files: by line regex (any language), by parsing (Julia)
end #end of module