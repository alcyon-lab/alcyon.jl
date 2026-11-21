# The DBLP client of alcyon.Citation: search queries (`dblp_query`), BibTeX records
# (`dblp_bib_record`, `dblp_get_bibfile`; `fetch_bibtex` with the fallback to the dblp knowledge
# graph, `sparql_record`, `bibtex_from_record`) and the "DBLP:" citation keys (`dblp_key`).
#
# Part of alcyon.Citation (module file packages/Citation/Citation.jl). Split off the module file
# in the concept-placement pass (2026):
#  - the DBLP lookups: Abdullah Küsgülü (the `citation-project` branch of
#    https://gitlab.com/alcyon-lab/alcyon.jl, 2021–2023; src/Citation.jl);
#  - `dblp_key`: from packages/Citation/sources.jl; `SPARQL_ENDPOINT`, `sparql_record`,
#    `bibtex_from_record`, `fetch_bibtex`: from doc/citations.jl (the documentation build). Written
#    for the documentation (2026), Zafeirakis Zafeirakopoulos.

export dblp_key

# from packages/Citation/Citation.jl (concept-placement pass), original author Abdullah Küsgülü
const __DBLP_query_link = "https://dblp.org/search/publ/api?format=json&q="
const __DBLP_rec_link = "https://dblp.org/rec/"
const __page_size = 10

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
        @warn "No result found with key: $(query_key)"   # fixed 2026: was the undefined `citation`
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

# from packages/Citation/sources.jl (dblp_key; concept-placement pass), original author
# Zafeirakis Zafeirakopoulos (2026)
"""    dblp_key(key) -- the DBLP record key of a `"DBLP:…"` citation key (`"journals/cacm/Kernighan73"`), or `nothing` for a query"""
dblp_key(key::AbstractString) = startswith(key, "DBLP:") ? String(key[6:end]) : nothing

# ---------------------------------------------------------------------------------------------
# from doc/citations.jl (SPARQL_ENDPOINT, sparql_record, bibtex_from_record, fetch_bibtex;
# concept-placement pass), original author Zafeirakis Zafeirakopoulos (2026): the BibTeX entry
# of a DBLP record from the dblp knowledge graph, for when dblp.org does not serve its .bib
# export to a program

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
