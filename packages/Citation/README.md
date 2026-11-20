# Citation.jl

Author: Abdullah Küsgülü. Originally the `citation-project` branch of
https://gitlab.com/alcyon-lab/alcyon.jl (2021–2023). A subpackage of Alcyon (submodule
`alcyon.Citation`): module file `Citation.jl` (was `src/Citation.jl` until consolidation step 5),
tests in `test/runtests.jl`.

Run the tests (offline, DBLP calls are stubbed) from the repository root:

```sh
test/jl.sh --project=. packages/Citation/test/runtests.jl
```

## Usage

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