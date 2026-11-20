# alcyon.jl
Alcyon - the CAS for Algebra, geometrY, Combinatorics, Optimization, and Number theory 

alcyon is a computational system for algebra, combinatorics, geometry, number theory and optimization.
It is based on JuliaLang.

## Citation.jl (temp in README for ease of reading)

A module to help you cite your code `inside` your code. 
Currently only uses DBLP as the citation source.

### Examples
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