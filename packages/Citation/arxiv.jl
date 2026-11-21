# The arXiv client of alcyon.Citation: the "arXiv:" citation keys (`arxiv_key`) and their
# BibTeX entries (`arxiv_bib_record`: the record from arXiv's API, `arxiv_atom`, read by
# `arxiv_record` and written as BibTeX by `bibtex_from_arxiv`). The counterpart of dblp.jl for
# preprints: `cite("arXiv:2301.12345")` (also old-style identifiers, `arXiv:math/0601001`, and
# versions, `arXiv:2301.12345v2`) is a bib key like `cite("DBLP:…")`, and the documentation
# build keeps its entry in doc/src/refs.bib under that very key (`bibtex_entry`, Citation.jl).
#
# Source: arXiv's API, https://export.arxiv.org/api/query?id_list=<id> (an Atom feed; see
# https://info.arxiv.org/help/api/). Etiquette of that API: one request at a time, at least
# three seconds apart (`ARXIV_DELAY`), with a generic User-Agent.
#
# Part of alcyon.Citation (module file packages/Citation/Citation.jl). Written for the
# documentation (2026), Zafeirakis Zafeirakopoulos.

export arxiv_key

const ARXIV_API = "https://export.arxiv.org/api/query"
const ARXIV_DELAY = 3.0                         # seconds between two requests to the API
const ARXIV_USER_AGENT = "alcyon.jl-Citation (Julia; arXiv API client)"
const __arxiv_last_request = Ref(0.0)           # time() of the last request

# arXiv identifiers (https://info.arxiv.org/help/arxiv_identifier.html), with an optional
# version: YYMM.NNNN (2007–2014) or YYMM.NNNNN (since 2015); before April 2007
# archive[.SUBJECT-CLASS]/YYMMNNN (`math/0601001`, `math.AG/0601001`, `hep-th/9711200`).
const __arxiv_new_id = r"^\d{4}\.\d{4,5}(v\d+)?\z"
const __arxiv_old_id = r"^[a-z]+(-[a-z]+)*(\.[A-Z]{2})?/\d{7}(v\d+)?\z"

"""
    arxiv_key(key) -> String or nothing

The arXiv identifier of an `"arXiv:…"` citation key (`"arXiv:2301.12345"` → `"2301.12345"`,
`"arXiv:math/0601001v2"` → `"math/0601001v2"`), or `nothing` for a query, a key of another
source or a malformed identifier. Both the new (`YYMM.NNNNN`) and the old
(`archive/YYMMNNN`) identifiers are recognised, with or without a version suffix `vN`.
"""
function arxiv_key(key::AbstractString)
    startswith(key, "arXiv:") || return nothing
    id = String(key[7:end])
    return occursin(__arxiv_new_id, id) || occursin(__arxiv_old_id, id) ? id : nothing
end

"""
    arxiv_atom(id) -> String or nothing

The Atom feed of arXiv's API for the identifier `id` (one HTTP request, waiting first so that
requests are at least `ARXIV_DELAY` seconds apart), or `nothing` when the API is not reachable.
"""
function arxiv_atom(id::AbstractString)
    wait = __arxiv_last_request[] + ARXIV_DELAY - time()
    wait > 0 && sleep(wait)
    res = try
        HTTP.get(ARXIV_API; query = ["id_list" => id, "max_results" => "1"],
                 headers = ["User-Agent" => ARXIV_USER_AGENT], request_timeout = 60, retry = false)
    catch err
        @warn "arXiv API not reachable" id err
        nothing
    finally
        __arxiv_last_request[] = time()
    end
    (res === nothing || res.status != 200) && return nothing
    return String(res.body)
end

# the text of an XML element, entities decoded, whitespace collapsed
function _xml_text(s::AbstractString)
    s = replace(s, r"&#x([0-9A-Fa-f]+);" => m -> string(Char(parse(Int, m[4:end-1]; base = 16))))
    s = replace(s, r"&#([0-9]+);" => m -> string(Char(parse(Int, m[3:end-1]))))
    s = replace(s, "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"", "&apos;" => "'")
    s = replace(s, "&amp;" => "&")
    return strip(replace(s, r"\s+" => " "))
end

function _xml_first(xml::AbstractString, tag::AbstractString)
    m = match(Regex("<$tag(?:\\s[^>]*)?>(.*?)</$tag>", "s"), xml)
    return m === nothing ? nothing : _xml_text(m[1])
end

"""
    arxiv_record(xml) -> Dict{String,Any} or nothing

The fields of the first entry of an Atom feed of arXiv's API: `id` (with the version of the
record), `title`, `authors` (in order), `year` (of the first version, `<published>`),
`primary_category`, and when present `doi`, `journal_ref`, `comment`. `nothing` when the feed
has no entry (an unknown identifier) or an error entry.
"""
function arxiv_record(xml::AbstractString)
    m = match(r"<entry>(.*?)</entry>"s, xml)
    m === nothing && return nothing
    e = m[1]
    id = _xml_first(e, "id")
    title = _xml_first(e, "title")
    published = _xml_first(e, "published")
    (id === nothing || title === nothing || published === nothing) && return nothing
    occursin("arxiv.org/api/errors", id) && return nothing
    d = Dict{String,Any}()
    d["id"] = replace(id, r"^https?://arxiv\.org/abs/" => "")
    d["title"] = title
    d["year"] = published[1:4]
    d["authors"] = [_xml_first(a[1], "name") for a in eachmatch(r"<author>(.*?)</author>"s, e)]
    filter!(!isnothing, d["authors"])
    pc = match(r"<arxiv:primary_category\b[^>]*\bterm=\"([^\"]+)\"", e)
    pc === nothing && (pc = match(r"<category\b[^>]*\bterm=\"([^\"]+)\"", e))
    pc === nothing || (d["primary_category"] = String(pc[1]))
    for (k, tag) in (("doi", "arxiv:doi"), ("journal_ref", "arxiv:journal_ref"), ("comment", "arxiv:comment"))
        v = _xml_first(e, tag)
        (v === nothing || isempty(v)) || (d[k] = v)
    end
    return d
end

# a field value for a BibTeX entry in braces: `&`, `%`, `#` escaped (titles from arXiv are
# TeX, but these characters are often written bare), unbalanced braces removed
function _bibtex_value(s::AbstractString)
    s = replace(s, r"(?<!\\)([&%#])" => s"\\\1")
    depth = 0
    for c in s
        depth += c == '{' ? 1 : c == '}' ? -1 : 0
        depth < 0 && break
    end
    return depth == 0 ? s : replace(s, r"[{}]" => "")
end

"""
    bibtex_from_arxiv(id, d) -> String

A BibTeX entry with the citation key `"arXiv:" * id` (the key of `cite`, so that
DocumenterCitations finds it) from the fields of [`arxiv_record`](@ref): `@article` with
`journal = {journal reference}` when arXiv has a journal reference for the paper, `@misc`
otherwise; `author`, `title`, `year`, `eprint = {id}`, `archivePrefix = {arXiv}`,
`primaryClass`, `doi` when present, `url = {https://arxiv.org/abs/id}`.
"""
function bibtex_from_arxiv(id::AbstractString, d::Dict{String,Any})
    fields = Pair{String,String}[]
    push!(fields, "author" => join(d["authors"], " and "))
    push!(fields, "title" => d["title"])
    haskey(d, "journal_ref") && push!(fields, "journal" => d["journal_ref"])
    push!(fields, "year" => d["year"])
    push!(fields, "eprint" => id)
    push!(fields, "archivePrefix" => "arXiv")
    haskey(d, "primary_category") && push!(fields, "primaryClass" => d["primary_category"])
    haskey(d, "doi") && push!(fields, "doi" => d["doi"])
    push!(fields, "url" => "https://arxiv.org/abs/$id")
    io = IOBuffer()
    println(io, "@", haskey(d, "journal_ref") ? "article" : "misc", "{arXiv:", id, ",")
    for (k, v) in fields
        println(io, "  ", rpad(k, 13), " = {", _bibtex_value(v), "},")
    end
    println(io, "  bibsource     = {arXiv, https://arxiv.org; entry built from the arXiv API (export.arxiv.org)}")
    println(io, "}")
    return String(take!(io))
end

"""
    arxiv_bib_record(id; atom = arxiv_atom) -> String or nothing

The BibTeX entry (key `"arXiv:" * id`) of the arXiv preprint `id` (`"2301.12345"`,
`"math/0601001v2"`): its record from arXiv's API (`atom(id)`, the Atom feed; [`arxiv_atom`](@ref)
by default, a canned feed in the tests) read by [`arxiv_record`](@ref) and written by
[`bibtex_from_arxiv`](@ref). `nothing` when the API is not reachable or does not know `id`.
"""
function arxiv_bib_record(id::AbstractString; atom = arxiv_atom)
    xml = atom(id)
    xml === nothing && return nothing
    d = arxiv_record(xml)
    d === nothing && return nothing
    return bibtex_from_arxiv(id, d)
end
