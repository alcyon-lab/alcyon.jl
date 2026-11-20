# alcyon.Citation (packages/Citation): cite your code inside your code (DBLP). Module file.
# Author: Abdullah Küsgülü (also as akusgulu), the `citation-project` branch of
# https://gitlab.com/alcyon-lab/alcyon.jl (2021–2023; src/Citation.jl). Subpackage of alcyon
# since the merge (packages/Citation/src/Citation.jl), on the standard layout
# (packages/Citation/Citation.jl, git mv) since consolidation step 5 (2026). Its logic is
# unchanged here; three bugs were fixed in commit badc784e. Tests: test/runtests.jl.
#   sources.jl   citations found by parsing Julia files, with the enclosing function (for the
#                documentation, doc/make.jl; 2026)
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
        split_cit = split(key, ":", limit=2)
        if length(split_cit) == 1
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

__citation_list = Dict{String,String}()
const __DBLP_query_link = "https://dblp.org/search/publ/api?format=json&q="
const __DBLP_rec_link = "https://dblp.org/rec/"
# `cite("...")` not preceded by an identifier character, so `recite("x")` is not a
# citation (fixed 2026: the old pattern r"cite[(\"]+([^\"]*)[\")]*" had no boundary).
const __citation_regex = r"(?<![A-Za-z0-9_!])cite\(\s*\"([^\"]*)\"\s*\)"
const __page_size = 10

function find_citation(citation::String)
    split_cit = split(citation, ":", limit=2)
    bib = nothing
    if length(split_cit) == 1
        return find_citation(__citation_list[citation])
    elseif split_cit[1] == "DBLP"
        bib = dblp_bib_record(String(split_cit[2]))
    else
    end
    return bib
end

function json_get_bibkey(json_str, index::Int64)
    return json_str["result"]["hits"]["hit"][index]["info"]["key"]
end

function dblp_query(query_key::String)
    res = HTTP.get(__DBLP_query_link * replace(query_key, " " => "+"))
    if res.status != 200
        return nothing
    end

    json_str = JSON.parse(String(res.body))
    bibkey = nothing
    if dblp_get_hitcount(json_str) == "0"
        @warn "No result found with key: $(citation)"
    elseif dblp_get_hitcount(json_str) == "1"
        bibkey = json_get_bibkey(json_str, 1)
    else
        println("Choose a publication for the query: ", query_key)
        hitcount = Base.parse(Int64, dblp_get_hitcount(json_str))
        dblp_print_titles(json_str, min(__page_size, hitcount))
        choice = 0
        while choice < 1 || choice > min(__page_size, hitcount)
            print("> ")
            input = readline()
            choice = Base.parse(Int64, input)
        end
        bibkey = json_get_bibkey(json_str, choice)
    end
    return bibkey
end

function dblp_bib_record(record_key::Union{String,SubString{String}})
    res = HTTP.get(__DBLP_rec_link * record_key * ".bib")
    if res.status != 200
        return nothing
    end
    return String(res.body)
end

function dblp_get_hitcount(json_str)
    return json_str["result"]["hits"]["@total"]
end

function dblp_get_bibfile(json_str, index)
    bib = HTTP.get(json_str["result"]["hits"]["hit"][index]["info"]["url"] * ".bib")
    return String(bib.body)
end

function dblp_print_titles(json_str, range::Int)
    for i = 1:range
        hit = json_str["result"]["hits"]["hit"][i]
        println(i, ": ", hit["info"]["title"])
    end
end

include("sources.jl")   # citations in Julia source files, by function (documentation, 2026)
end #end of module