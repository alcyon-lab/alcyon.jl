# Written by Zafeirakis Zafeirakopoulos for alcyon (2026).
# Citations in the documentation of alcyon (included by docs/make.jl).
#
# The authors cite inside their functions with `cite("DBLP:…")` or `cite("arXiv:…")`
# (alcyon.Citation). At build time this file
#   1. scans src/**/*.jl for those calls and associates each with its function and module
#      (`alcyon.Citation.citations_in_directory`: the file is parsed, not grepped);
#   2. keeps docs/src/refs.bib up to date: the BibTeX entry of every cited key is fetched once
#      (`alcyon.Citation.bibtex_entry`, by the prefix of the key: for "DBLP:" keys
#      `fetch_bibtex`, DBLP's own .bib export or, when dblp.org is not reachable by a program,
#      DBLP's SPARQL endpoint, the dblp knowledge graph; for "arXiv:" keys `arxiv_bib_record`,
#      arXiv's API) and committed with the file, so the build works offline when every key is
#      cached. (The SPARQL client was in this file until the concept-placement pass, 2026; it is
#      now src/Citation/dblp.jl; the arXiv client is src/Citation/arxiv.jl, 2026.)
#   3. writes docs/src/citations.md, the "Citations by function" page, where every citing function
#      is a cross-reference to its docstring and every key a DocumenterCitations `@cite` link;
#   4. appends a "References" section with those `@cite` links to the docstring of every citing
#      function (in memory, for this build), so the papers appear in the API entries.

using alcyon
using alcyon.Citation: Citation, SourceCitation, citations_in_directory, citation_keys,
                       citation_source, bibtex_entry

# ---------------------------------------------------------------------------------------------
# 1. modules of the citing functions

"""
    module_path(file, root) -> String

The module of a file of `src/`, from its folder (the layout rule of alcyon: the folder
`src/A/B` is the module `alcyon.A.B`, and `src/alcyon.jl` is `alcyon` itself; the module files
`B/B.jl` and the topic files of a folder belong to the folder's module). Until the layout
restructure of 2026 the module folders were `packages/A/B`.
"""
function module_path(file::AbstractString, root::AbstractString)
    rel = replace(relpath(file, joinpath(root, "src")), '\\' => '/')
    return join(["alcyon"; split(dirname(rel), '/'; keepempty = false)], ".")
end

"""
    full_module_path(file, modules, root) -> String

The module of a citation: the folder's module (`module_path`) followed by the modules declared
in the file around the call, except that the `module X` of the module file `X/X.jl` (and the
`module alcyon` of `src/alcyon.jl`) is the folder's module itself.
"""
function full_module_path(file::AbstractString, mods::AbstractVector{<:AbstractString}, root::AbstractString)
    folder = module_path(file, root)
    if !isempty(mods) && mods[1] == basename(dirname(file)) &&
       basename(file) == basename(dirname(file)) * ".jl"
        mods = mods[2:end]
    elseif !isempty(mods) && mods[1] == "alcyon" && folder == "alcyon" && basename(file) == "alcyon.jl"
        mods = mods[2:end]          # src/alcyon.jl: the module alcyon itself
    end
    return join([folder; mods], ".")
end

"the module reached from `start` through the names `parts` (`[\"A\", \"B\"]` for `start.A.B`), or `nothing`"
function resolve_module(start::Module, parts)
    m = start
    for s in parts
        isdefined(m, Symbol(s)) || return nothing
        m = getfield(m, Symbol(s))
        m isa Module || return nothing
    end
    return m
end

"the module `alcyon.A.B` as an object, or `nothing`"
resolve_module(path::AbstractString) = resolve_module(alcyon, split(path, '.')[2:end])

"whether `mod.name` (a possibly qualified name) has a docstring, i.e. can be `@ref`-linked"
function has_docstring(mod::Module, name::AbstractString)
    parts = split(name, '.')
    # qualified definitions, e.g. `Geometry.VisualizeDecomposition` (concept-placement pass,
    # 2026: the walk is resolve_module's, it was written out here a second time)
    m = resolve_module(mod, parts[1:end-1])
    m === nothing && return false
    b = Docs.Binding(m, Symbol(parts[end]))
    return !isempty(Documenter.DocSystem.getdocs(b))
end

# ---------------------------------------------------------------------------------------------
# 2. the bibliography file

"the keys of the entries of a BibTeX file"
function bibtex_keys(path::AbstractString)
    isfile(path) || return String[]
    return [String(m.captures[1]) for m in eachmatch(r"^@\w+\s*\{\s*([^,\s]+)\s*,"m, read(path, String))]
end

"""
    update_bibliography!(path, keys; fetch = bibtex_entry) -> (resolved, unresolved)

Make sure the BibTeX file `path` holds an entry for every bib key of `keys` (citation keys
`"DBLP:…"` and `"arXiv:…"`, `citation_source`; queries and keys of other sources are
unresolved): the missing ones are fetched (`fetch(key)`, the entry under the key itself; by
default `bibtex_entry`, from DBLP or arXiv by the prefix of the key) and appended. Returns the
citation keys that have an entry and those that could not be resolved.
"""
function update_bibliography!(path::AbstractString, keys::AbstractVector{<:AbstractString};
                              fetch = bibtex_entry)
    present = Set(bibtex_keys(path))
    resolved, unresolved = String[], String[]
    new_entries = String[]
    for key in keys
        if citation_source(key) === nothing
            push!(unresolved, key)        # a query, not a bib key: resolve it in the code first
        elseif key in present
            push!(resolved, key)
        else
            entry = fetch(key)
            if entry === nothing
                push!(unresolved, key)
            else
                push!(new_entries, entry)
                push!(resolved, key)
                push!(present, key)
            end
        end
    end
    if !isempty(new_entries)
        open(path, "a") do io
            for e in new_entries
                print(io, "\n", e)
            end
        end
        @info "refs.bib: $(length(new_entries)) new entries" path
    end
    return resolved, unresolved
end

# ---------------------------------------------------------------------------------------------
# 3. the page

"""
    write_citations_page(path, citations, resolved, root)

The "Citations by function" page: for every file (in the order of `citations`) its module, and
for every function of the file the keys it cites. A function with a docstring is a
cross-reference to it; a key with an entry in the bibliography is an `@cite` link.
"""
function write_citations_page(path::AbstractString, cs::AbstractVector{SourceCitation},
                              resolved, root::AbstractString)
    resolved = Set(resolved)
    io = IOBuffer()
    println(io, """
    # Citations by function

    The papers that the functions of alcyon implement or use, as cited by their authors inside
    the code with `cite("DBLP:…")` (a DBLP record) or `cite("arXiv:…")` (an arXiv preprint)
    ([Citation](Citation/index.md)). This page is generated at build time by `docs/make.jl`: it parses
    the Julia files of `src/` (`citations_in_directory`), associates every citation with its
    enclosing function and module, and links the keys to the [References](references.md), whose
    entries are fetched once from DBLP or arXiv. Add a citation by adding a `cite("DBLP:…")` or
    `cite("arXiv:…")` call to the function (and the function's docstring, if it refers to the
    paper, with `[DBLP:…](@cite)` or `[arXiv:…](@cite)`).
    """)
    files = unique([c.file for c in cs])
    for file in files
        rel = replace(relpath(file, root), '\\' => '/')
        in_file = [c for c in cs if c.file == file]
        funcs = unique([(c.modules, c.func) for c in in_file])
        println(io, "## `", rel, "`\n")
        for (mods, func) in funcs
            modpath = full_module_path(file, mods, root)
            mod = resolve_module(modpath)
            name = func === nothing ? "(top level)" : func
            full = "$modpath.$name"
            label = if func !== nothing && mod !== nothing && has_docstring(mod, func)
                "[`$full`](@ref)"
            else
                "`$full`"
            end
            keys_of = unique([c.key for c in in_file if c.modules == mods && c.func == func])
            cites = [k in resolved ? "[$k](@cite)" : "`$k` (no bibliography entry)" for k in keys_of]
            lines = unique([c.line for c in in_file if c.modules == mods && c.func == func])
            println(io, "- ", label, " (line", length(lines) > 1 ? "s " : " ", join(lines, ", "), "): ",
                    join(cites, ", "))
        end
        println(io)
    end
    write(path, String(take!(io)))
    return path
end

"""
    add_references_to_docstrings!(citations, resolved, root) -> Int

Append a "References" section to the docstring of every citing function, listing the keys
the function cites (`[key](@cite)` for the keys with a bibliography entry), so that the papers
appear in the function's entry of the API documentation. Only the in-memory docstrings
(`Base.Docs` metadata) of this Julia session are changed, not the source files. The `cite`
calls in the code remain the single source. A function with several documented methods gets
the section on the docstrings written in the file of the call (on all of them if none is).
Keys the docstring already cites with `(@cite)` are not repeated. Returns the number of
docstrings changed.
"""
function add_references_to_docstrings!(cs::AbstractVector{SourceCitation}, resolved,
                                       root::AbstractString)
    resolved = Set(resolved)
    changed = 0
    for file in unique([c.file for c in cs])
        in_file = [c for c in cs if c.file == file]
        for (mods, func) in unique([(c.modules, c.func) for c in in_file])
            func === nothing && continue
            mod = resolve_module(full_module_path(file, mods, root))
            (mod === nothing || !has_docstring(mod, func)) && continue
            parts = split(func, '.')
            m = resolve_module(mod, parts[1:end-1])
            docs = Documenter.DocSystem.getdocs(Docs.Binding(m, Symbol(parts[end])))
            # (a docstring of Base, e.g. of a function a method extends, has a path relative to
            # Julia's sources, which realpath cannot resolve)
            here = [d for d in docs if (p = get(d.data, :path, ""); isfile(p) && realpath(p) == realpath(file))]
            targets = isempty(here) ? docs : here
            keys_of = unique([c.key for c in in_file if c.modules == mods && c.func == func])
            for d in targets
                text = join(string.(d.text))
                new = [k for k in keys_of if !occursin("[$k](@cite)", text)]
                isempty(new) && continue
                items = [k in resolved ? "- [$k](@cite)" : "- `$k` (no bibliography entry)" for k in new]
                d.text = Core.svec(d.text..., "\n\n# References\n\n" * join(items, "\n") * "\n")
                d.object = nothing          # re-parsed from the new text
                changed += 1
            end
        end
    end
    return changed
end

"""
    build_citations!(root) -> (citations, resolved, unresolved)

Steps 1–3 for the repository at `root`: scan `src/`, update `docs/src/refs.bib`, write
`docs/src/citations.md`.
"""
function build_citations!(root::AbstractString)
    cs = citations_in_directory(joinpath(root, "src"))
    bib = joinpath(root, "docs", "src", "refs.bib")
    resolved, unresolved = update_bibliography!(bib, citation_keys(cs))
    isempty(unresolved) || @warn "citations without a bibliography entry (queries, keys of unknown sources, or DBLP/arXiv not reachable)" unresolved
    write_citations_page(joinpath(root, "docs", "src", "citations.md"), cs, resolved, root)
    n = add_references_to_docstrings!(cs, resolved, root)
    @info "citations: $(length(cs)) calls in $(length(unique(c.file for c in cs))) files, $(length(resolved)) keys in refs.bib, references added to $n docstrings"
    return cs, resolved, unresolved
end
