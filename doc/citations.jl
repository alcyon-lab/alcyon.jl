# Citations in the documentation of alcyon (included by doc/make.jl).
#
# The authors cite inside their functions with `cite("DBLP:…")` (alcyon.Citation). At build
# time this file
#   1. scans packages/**/*.jl for those calls and associates each with its function and module
#      (`alcyon.Citation.citations_in_directory`: the file is parsed, not grepped);
#   2. keeps doc/src/refs.bib up to date: the BibTeX entry of every cited key is fetched once
#      (`alcyon.Citation.dblp_bib_record`, DBLP's own .bib export; when dblp.org is not reachable
#      by a program, from DBLP's SPARQL endpoint, the dblp knowledge graph) and committed with the
#      file, so the build works offline when every key is cached;
#   3. writes doc/src/citations.md, the "Citations by function" page, where every citing function
#      is a cross-reference to its docstring and every key a DocumenterCitations `@cite` link.

using alcyon
using alcyon.Citation: Citation, SourceCitation, citations_in_directory, citation_keys, dblp_key
const HTTP = alcyon.Citation.HTTP
const JSON = alcyon.Citation.JSON

# ---------------------------------------------------------------------------------------------
# 1. modules of the citing functions

"""
    module_path(file, root) -> String

The module of a file of `packages/`, from its folder (the layout rule of alcyon: the folder
`packages/A/B` is the module `alcyon.A.B`; the module files `B/B.jl` and the topic files of a
folder belong to the folder's module).
"""
function module_path(file::AbstractString, root::AbstractString)
    rel = replace(relpath(file, joinpath(root, "packages")), '\\' => '/')
    return join(["alcyon"; split(dirname(rel), '/'; keepempty = false)], ".")
end

"""
    full_module_path(file, modules, root) -> String

The module of a citation: the folder's module (`module_path`) followed by the modules declared
in the file around the call, except that the `module X` of the module file `X/X.jl` is the
folder's module itself.
"""
function full_module_path(file::AbstractString, mods::AbstractVector{<:AbstractString}, root::AbstractString)
    folder = module_path(file, root)
    if !isempty(mods) && mods[1] == basename(dirname(file)) &&
       basename(file) == basename(dirname(file)) * ".jl"
        mods = mods[2:end]
    end
    return join([folder; mods], ".")
end

"the module `alcyon.A.B` as an object, or `nothing`"
function resolve_module(path::AbstractString)
    m = alcyon
    for s in split(path, '.')[2:end]
        isdefined(m, Symbol(s)) || return nothing
        m = getfield(m, Symbol(s))
        m isa Module || return nothing
    end
    return m
end

"whether `mod.name` (a possibly qualified name) has a docstring, i.e. can be `@ref`-linked"
function has_docstring(mod::Module, name::AbstractString)
    parts = split(name, '.')
    for s in parts[1:end-1]        # qualified definitions, e.g. `Geometry.VisualizeDecomposition`
        isdefined(mod, Symbol(s)) || return false
        mod = getfield(mod, Symbol(s))
        mod isa Module || return false
    end
    b = Docs.Binding(mod, Symbol(parts[end]))
    return !isempty(Documenter.DocSystem.getdocs(b))
end

# ---------------------------------------------------------------------------------------------
# 2. the bibliography file

"the keys of the entries of a BibTeX file"
function bibtex_keys(path::AbstractString)
    isfile(path) || return String[]
    return [String(m.captures[1]) for m in eachmatch(r"^@\w+\s*\{\s*([^,\s]+)\s*,"m, read(path, String))]
end

const SPARQL_ENDPOINT = "https://sparql.dblp.org/sparql"

"""
    sparql_record(key) -> Dict{String,Any} or nothing

The fields of the DBLP record `key` (`journals/corr/BreuerZ15`) from the dblp knowledge graph:
`title`, `year`, `type` (the BibTeX type), `authors` (in order), and when present `journal`,
`volume`, `number`, `pages`, `doi`, `booktitle`, `series`, `publisher`, `venue`.
"""
function sparql_record(key::AbstractString)
    rec = "<https://dblp.org/rec/$key>"
    q = """
    PREFIX dblp: <https://dblp.org/rdf/schema#>
    SELECT ?title ?year ?type ?venue ?journal ?volume ?issue ?pages ?doi ?book ?series ?publisher ?ord ?name WHERE {
      $rec dblp:title ?title ; dblp:yearOfPublication ?year ; dblp:bibtexType ?type .
      OPTIONAL { $rec dblp:publishedIn ?venue }
      OPTIONAL { $rec dblp:publishedInJournal ?journal }
      OPTIONAL { $rec dblp:publishedInJournalVolume ?volume }
      OPTIONAL { $rec dblp:publishedInJournalVolumeIssue ?issue }
      OPTIONAL { $rec dblp:pagination ?pages }
      OPTIONAL { $rec dblp:doi ?doi }
      OPTIONAL { $rec dblp:publishedInBook ?book }
      OPTIONAL { $rec dblp:publishedInSeries ?series }
      OPTIONAL { $rec dblp:publishedBy ?publisher }
      $rec dblp:hasSignature ?s . ?s dblp:signatureOrdinal ?ord ; dblp:signatureDblpName ?name .
    } ORDER BY ?ord
    """
    res = try
        HTTP.get(SPARQL_ENDPOINT; query = ["query" => q],
                 headers = ["Accept" => "application/sparql-results+json"])
    catch err
        @warn "DBLP SPARQL endpoint not reachable" key err
        return nothing
    end
    res.status == 200 || return nothing
    rows = JSON.parse(String(res.body))["results"]["bindings"]
    isempty(rows) && return nothing
    val(row, k) = haskey(row, k) ? String(row[k]["value"]) : nothing
    d = Dict{String,Any}()
    first_row = rows[1]
    d["title"] = rstrip(val(first_row, "title"), '.')
    d["year"] = val(first_row, "year")
    d["type"] = lowercase(last(split(val(first_row, "type"), '#')))
    for (k, f) in (("journal", "journal"), ("volume", "volume"), ("number", "issue"), ("pages", "pages"),
                   ("booktitle", "book"), ("series", "series"), ("publisher", "publisher"), ("venue", "venue"))
        v = val(first_row, f)
        v === nothing || (d[k] = v)
    end
    doi = val(first_row, "doi")
    doi === nothing || (d["doi"] = replace(doi, r"^https?://(dx\.)?doi\.org/" => ""))
    authors = Dict{Int,String}()
    for row in rows
        authors[parse(Int, val(row, "ord"))] = val(row, "name")
    end
    d["authors"] = [authors[k] for k in sort!(collect(keys(authors)))]
    return d
end

"a BibTeX entry from the fields of `sparql_record` (DBLP's key, type and field names)"
function bibtex_from_record(key::AbstractString, d::Dict{String,Any})
    fields = Pair{String,String}[]
    push!(fields, "author" => join(d["authors"], " and "))
    push!(fields, "title" => d["title"])
    t = d["type"]
    if t == "article"
        haskey(d, "journal") && push!(fields, "journal" => d["journal"])
        haskey(d, "volume") && push!(fields, "volume" => d["volume"])
        haskey(d, "number") && push!(fields, "number" => d["number"])
    else
        bt = get(d, "booktitle", get(d, "venue", nothing))
        bt === nothing || push!(fields, "booktitle" => bt)
        haskey(d, "series") && push!(fields, "series" => d["series"])
        haskey(d, "publisher") && push!(fields, "publisher" => d["publisher"])
    end
    haskey(d, "pages") && push!(fields, "pages" => replace(d["pages"], "-" => "--"))
    push!(fields, "year" => d["year"])
    haskey(d, "doi") && push!(fields, "doi" => d["doi"])
    push!(fields, "url" => "https://dblp.org/rec/$key")
    io = IOBuffer()
    println(io, "@", t, "{DBLP:", key, ",")
    for (k, v) in fields
        println(io, "  ", rpad(k, 9), " = {", v, "},")
    end
    println(io, "  bibsource = {dblp computer science bibliography, https://dblp.org; entry built from the dblp knowledge graph (sparql.dblp.org)}")
    println(io, "}")
    return String(take!(io))
end

"""
    fetch_bibtex(key) -> String or nothing

The BibTeX entry of the DBLP record `key`: DBLP's own export through
`alcyon.Citation.dblp_bib_record`, or, when dblp.org does not serve it to a program, an entry
built from the dblp knowledge graph (`sparql_record`).
"""
function fetch_bibtex(key::AbstractString)
    bib = try
        Citation.dblp_bib_record(key)
    catch err
        @warn "dblp.org not reachable" key err
        nothing
    end
    if bib isa AbstractString && startswith(lstrip(bib), "@") && occursin(key, bib)
        return String(bib)
    end
    d = sparql_record(key)
    d === nothing && return nothing
    return bibtex_from_record(key, d)
end

"""
    update_bibliography!(path, keys) -> (resolved, unresolved)

Make sure the BibTeX file `path` holds an entry for every DBLP key of `keys` (citation keys
`"DBLP:…"`; other keys are unresolved): the missing ones are fetched (`fetch_bibtex`) and
appended. Returns the citation keys that have an entry and those that could not be resolved.
"""
function update_bibliography!(path::AbstractString, keys::AbstractVector{<:AbstractString})
    present = Set(bibtex_keys(path))
    resolved, unresolved = String[], String[]
    new_entries = String[]
    for key in keys
        rec = dblp_key(key)
        if rec === nothing
            push!(unresolved, key)        # a query, not a bib key: resolve it in the code first
        elseif key in present
            push!(resolved, key)
        else
            entry = fetch_bibtex(rec)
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
    the code with `cite("DBLP:…")` ([Citation](citation.md)). This page is generated at build
    time by `doc/make.jl`: it parses the Julia files of `packages/` (`citations_in_directory`),
    associates every citation with its enclosing function and module, and links the keys to the
    [References](references.md). Add a citation by adding a `cite("DBLP:…")` call to the function
    (and the function's docstring, if it refers to the paper, with `[DBLP:…](@cite)`).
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
    build_citations!(root) -> (citations, resolved, unresolved)

Steps 1–3 for the repository at `root`: scan `packages/`, update `doc/src/refs.bib`, write
`doc/src/citations.md`.
"""
function build_citations!(root::AbstractString)
    cs = citations_in_directory(joinpath(root, "packages"))
    bib = joinpath(root, "doc", "src", "refs.bib")
    resolved, unresolved = update_bibliography!(bib, citation_keys(cs))
    isempty(unresolved) || @warn "citations without a bibliography entry (query keys, or DBLP not reachable)" unresolved
    write_citations_page(joinpath(root, "doc", "src", "citations.md"), cs, resolved, root)
    @info "citations: $(length(cs)) calls in $(length(unique(c.file for c in cs))) files, $(length(resolved)) keys in refs.bib"
    return cs, resolved, unresolved
end
