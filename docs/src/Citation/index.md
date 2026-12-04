# Citation

```@meta
CurrentModule = alcyon.Citation
```

`alcyon.Citation` (`src/Citation/`) is a module to help you cite your code *inside* your
code, by **Abdullah Küsgülü** (originally the `citation-project` branch of
https://gitlab.com/alcyon-lab/alcyon.jl, 2021–2023). Two citation sources are supported: DBLP
(`cite("DBLP:journals/cacm/Kernighan73")`, a DBLP record key; also queries, resolved through
DBLP's search) and arXiv (`cite("arXiv:1501.07773")`, an arXiv identifier, new or old style,
with or without a version: `arXiv:math/0601001v2`). It is loaded first by `src/alcyon.jl`, so that every module can
`using ..Citation: cite` and cite the papers it implements inside its functions; the
documentation shows them in a "References" section of each citing function's docstring, and
collects them on the [Citations by function](../citations.md) page and in the
[References](../references.md).

| File | Contents |
|---|---|
| `Citation.jl` | the recording API: [`cite`](@ref), [`@enable_citations`](@ref) / [`@disable_citations`](@ref), [`resolve_queries`](@ref), [`export_citations`](@ref); the sources of bib keys, by prefix: [`citation_source`](@ref), [`bibtex_entry`](@ref) (2026) |
| `dblp.jl` | the DBLP client: `dblp_query`, `dblp_bib_record`, `dblp_get_bibfile`, ..., [`dblp_key`](@ref), and [`fetch_bibtex`](@ref) with its fallback to the dblp knowledge graph ([`sparql_record`](@ref), [`bibtex_from_record`](@ref); from `docs/citations.jl`, 2026) |
| `arxiv.jl` | the arXiv client (2026): [`arxiv_key`](@ref), [`arxiv_bib_record`](@ref) (the BibTeX entry of a preprint, under the key `arXiv:…`), built from arXiv's API ([`arxiv_atom`](@ref), [`arxiv_record`](@ref), [`bibtex_from_arxiv`](@ref)) |
| `sources.jl` | citations in source files: by line regex, any language ([`cite_from_file`](@ref), [`replace_queries`](@ref)); by parsing Julia files, with the enclosing function ([`citations_in_file`](@ref), [`citations_in_directory`](@ref), [`SourceCitation`](@ref), [`citation_keys`](@ref); 2026, for the documentation) |
| `test/Citation/runtests.jl` | tests, offline (the DBLP and arXiv calls are stubbed): `test/jl.sh --project=. test/Citation/runtests.jl` |

## Usage

Citing a program written in Julia:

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

julia> using alcyon
julia> using alcyon.Citation
julia> @enable_citations
julia> f()
julia> g()
julia> resolve_queries()
# Export with
julia> open("citations.bib", "w") do out export_citations(out) end
# or
julia> export_citations(stdout) # pipe somewhere
```

`cite` is a no-op until `@enable_citations` is run, so the calls cost nothing in normal use. A
query (`"zafeirakis polyhedral"`) is resolved to a DBLP key by `resolve_queries` (interactively
when DBLP returns several hits; a query without a hit is skipped with a warning and stays
unresolved, and `export_citations` skips unresolved queries with a warning); a key (`"DBLP:journals/cacm/Kernighan73"`,
`"arXiv:1501.07773"`) is used as is, and `export_citations` fetches its entry from DBLP or
arXiv.
`replace_queries(file)` rewrites the queries of a file into keys.

Citing a program written in any language by parsing the source code:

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
```

```julia
julia> using alcyon
julia> using alcyon.Citation
julia> @enable_citations
julia> cite_from_file("file.c")
julia> resolve_queries()
# Export with
julia> open("citations.bib", "w") do out export_citations(out) end
# or
julia> export_citations(stdout) # pipe somewhere
```

## Citations in the documentation

The documentation build (`docs/make.jl`, `docs/citations.jl`) does not run the code: it parses
every Julia file of `src/` with [`citations_in_directory`](@ref) and associates each
`cite("…")` call with its enclosing function and module (long and short function forms,
functors, qualified names, nested modules). The DBLP and arXiv keys found are kept in
`docs/src/refs.bib` (committed; a missing key is fetched once by [`bibtex_entry`](@ref): a DBLP
key from DBLP's `.bib` export through `dblp_bib_record` or, when dblp.org does not serve
programs, from DBLP's SPARQL endpoint; an arXiv key from arXiv's API,
`https://export.arxiv.org/api/query?id_list=…`, one request at a time and at least three
seconds apart, as an `@misc` entry, or `@article` when arXiv has a journal reference, with
`eprint`, `archivePrefix = {arXiv}`, `primaryClass` and `url`), and DocumenterCitations renders
them; the entry of a key is stored under the key itself. The build appends to the docstring of every citing function
a "References" section with its keys (in memory, for the build only; the `cite` calls stay the
single source), unless the docstring already cites them. Inside a docstring,
`[DBLP:…](@cite)` and `[arXiv:…](@cite)` refer to the same entries.

```julia
using alcyon.Citation
cs = citations_in_directory("src")           # every cite("…") call, with file, line, function, modules
citation_keys(cs)                            # the distinct keys
```

## Credits

- **Abdullah Küsgülü** (also as akusgulu): the module (parser, DBLP lookup, bib file
  generation, CLI), 2021–2023. Three bugs were fixed at the merge (commit `2e71ce6e`: the regex
  boundary, every `cite` on a line, per-cite replacement).
- The scanner of Julia files in `sources.jl`, `dblp_key` and the SPARQL fallback in `dblp.jl`
  (`fetch_bibtex`, `sparql_record`, `bibtex_from_record`, formerly in `docs/citations.jl`):
  2026, for the documentation. The concept-placement pass (2026) split the module file into
  `dblp.jl` and `sources.jl` (`cite_from_file`, `replace_queries` are Küsgülü's).
- The arXiv source (`arxiv.jl`, `citation_source`, `bibtex_entry`): 2026, for the
  documentation.

## API

```@docs
Main.alcyon.Citation
```

```@autodocs
Modules = [Main.alcyon.Citation]
Filter = t -> !(t isa Module)
```
