# Tests for the Citation subpackage (src/Citation, submodule alcyon.Citation): cite your code
# inside your code (DBLP and arXiv sources).
# Authors of the tested code: Abdullah Küsgülü (alcyon-lab branch citation-project), and for
# the arXiv sources (arxiv.jl, 2026) Zafeirakis Zafeirakopoulos; tests written for alcyon (2026)
# by Zafeirakis Zafeirakopoulos.
#
# Run from the repository root:   test/jl.sh --project=. test/Citation/runtests.jl
#
# OFFLINE ONLY. Nothing here contacts dblp.org or arxiv.org:
#  * dblp_query, dblp_bib_record and dblp_get_bibfile do HTTP requests; they are not called.
#    Nor is arxiv_atom (arXiv's API): the arXiv tests read canned Atom feeds (saved below).
#    To exercise resolve_queries / export_citations, dblp_query and dblp_bib_record are
#    replaced at run time (in this Julia session only; the source file is untouched) by stubs
#    returning canned data. The real network functions are listed at the end as @test_skip.
#  * Files used by cite_from_file / replace_queries are written to a temporary directory
#    created under test/ and removed afterwards.

using Test
using alcyon
using alcyon.Citation

const C = alcyon.Citation

# @enable_citations / @disable_citations redefine `cite` at macro-expansion time, so they
# must be expanded at run time (not when the enclosing @testset is expanded), and later
# calls to `cite` must go through invokelatest.
enable_citations!()  = Core.eval(@__MODULE__, :($C.@enable_citations))
disable_citations!() = Core.eval(@__MODULE__, :($C.@disable_citations))
cite_now(x) = Base.invokelatest(C.cite, x)
reset_citations!() = empty!(C.__citation_list)

@testset "Citation (offline)" begin

    @testset "module and exports" begin
        @test C isa Module
        for s in (:cite, :resolve_queries, :export_citations, :cite_from_file, :replace_queries,
                  Symbol("@enable_citations"), Symbol("@disable_citations"))
            @test s in names(C)
            @test isdefined(C, s)
        end
        @test C.__DBLP_query_link == "https://dblp.org/search/publ/api?format=json&q="
        @test C.__DBLP_rec_link == "https://dblp.org/rec/"
        @test C.__page_size == 10
        @test C.__citation_list isa Dict{String,String}
    end

    @testset "cite is a no-op until enabled; enable/disable" begin
        reset_citations!()
        disable_citations!()
        @test cite_now("zafeirakis polyhedral") === nothing
        @test isempty(C.__citation_list)

        enable_citations!()
        cite_now("zafeirakis polyhedral")
        cite_now("DBLP:journals/cacm/Kernighan73")
        cite_now(SubString("xx DBLP:conf/issac/Foo20 yy", 4, 24))
        @test C.__citation_list == Dict("zafeirakis polyhedral" => "",
                                        "DBLP:journals/cacm/Kernighan73" => "",
                                        "DBLP:conf/issac/Foo20" => "")
        cite_now("zafeirakis polyhedral")            # citing twice records once
        @test length(C.__citation_list) == 3
        @test_throws MethodError cite_now(:not_a_string)

        disable_citations!()
        cite_now("something else")
        @test !haskey(C.__citation_list, "something else")
        reset_citations!()
    end

    @testset "citation regex" begin
        rx = C.__citation_regex
        m = match(rx, "    /* cite(\"zafeirakis polyhedral\") */")
        @test m !== nothing && m[1] == "zafeirakis polyhedral"
        @test match(rx, "cite(\"DBLP:journals/cacm/Kernighan73\")")[1] == "DBLP:journals/cacm/Kernighan73"
        @test [x[1] for x in eachmatch(rx, "cite(\"a b\"); cite(\"c\")")] == ["a b", "c"]
        @test match(rx, "cite_from_file(\"x.c\")") === nothing
        @test match(rx, "export_citations(stdout)") === nothing
        @test match(rx, "no citation here") === nothing
        # fixed: the regex now has a boundary, so `recite("x")` / `excite("x")` are not citations
        @test match(rx, "recite(\"x\")") === nothing
        @test match(rx, "excite(\"x\")") === nothing
        @test match(rx, "Citation.cite(\"x\")")[1] == "x"      # qualified call still counts
        @test match(rx, "cite( \"spaced\" )")[1] == "spaced"
    end

    mktempdir(@__DIR__; prefix = "tmp_citation_") do dir
        src = joinpath(dir, "file.c")
        write(src, """
        /*file.c*/
        void f(){
            /* cite("zafeirakis polyhedral") */
        }
        void g(){
            /* cite("DBLP:journals/cacm/Kernighan73") */
        }
        void h(){ /* cite("first query") and cite("second query") */ }
        """)

        @testset "cite_from_file" begin
            reset_citations!()
            disable_citations!()
            Base.invokelatest(C.cite_from_file, src)
            @test isempty(C.__citation_list)          # disabled -> nothing recorded

            enable_citations!()
            Base.invokelatest(C.cite_from_file, src)
            @test haskey(C.__citation_list, "zafeirakis polyhedral")
            @test haskey(C.__citation_list, "DBLP:journals/cacm/Kernighan73")
            @test haskey(C.__citation_list, "first query")
            @test all(==(""), values(C.__citation_list))
            # fixed: every cite(...) on a line is recorded
            @test haskey(C.__citation_list, "second query")
            @test_throws SystemError C.cite_from_file(joinpath(dir, "does_not_exist.c"))
            disable_citations!()
        end

        @testset "resolve_queries (DBLP lookup stubbed)" begin
            reset_citations!()
            C.__citation_list["DBLP:journals/cacm/Kernighan73"] = ""
            C.resolve_queries()          # only bib keys -> nothing to resolve, no network access
            @test C.__citation_list == Dict("DBLP:journals/cacm/Kernighan73" => "")

            # session-local stub of the network lookup
            Core.eval(C, :(dblp_query(q::String) = "conf/stub/" * replace(q, " " => "_")))
            C.__citation_list["zafeirakis polyhedral"] = ""
            C.__citation_list["first query"] = ""
            C.__citation_list["second query"] = ""
            Base.invokelatest(C.resolve_queries)
            @test C.__citation_list["zafeirakis polyhedral"] == "DBLP:conf/stub/zafeirakis_polyhedral"
            @test C.__citation_list["first query"] == "DBLP:conf/stub/first_query"
            @test C.__citation_list["DBLP:journals/cacm/Kernighan73"] == ""
        end

        @testset "replace_queries" begin
            # uses the entries resolved in the previous testset
            C.replace_queries(src)
            out = joinpath(dir, "file_cited.c")
            @test isfile(out)
            txt = read(out, String)
            @test occursin("cite(\"DBLP:conf/stub/zafeirakis_polyhedral\")", txt)
            @test !occursin("cite(\"zafeirakis polyhedral\")", txt)
            @test occursin("cite(\"DBLP:journals/cacm/Kernighan73\")", txt)   # bib keys kept
            @test occursin("cite(\"zafeirakis polyhedral\")", read(src, String)) # original untouched
            # fixed: on a line with two cites, each is replaced by its own key
            @test occursin("cite(\"DBLP:conf/stub/first_query\") and cite(\"DBLP:conf/stub/second_query\")", txt)
            @test count("DBLP:conf/stub/first_query", txt) == 1

            cp(src, joinpath(dir, "copy.c"))
            C.replace_queries(joinpath(dir, "copy.c"), true)       # overwrite in place
            @test occursin("DBLP:conf/stub/zafeirakis_polyhedral", read(joinpath(dir, "copy.c"), String))
            @test !isfile(joinpath(dir, "copy_cited.c"))

            other = joinpath(dir, "other.jl")
            write(other, "cite(\"never recorded\")\n")
            @test_throws KeyError C.replace_queries(other)         # unknown query
        end

        @testset "DBLP JSON helpers (canned JSON)" begin
            json = Dict("result" => Dict("hits" => Dict(
                "@total" => "2",
                "hit" => [Dict("info" => Dict("key" => "journals/x/A1", "title" => "Title A", "url" => "u1")),
                          Dict("info" => Dict("key" => "conf/y/B2", "title" => "Title B", "url" => "u2"))])))
            @test C.dblp_get_hitcount(json) == "2"
            @test C.json_get_bibkey(json, 1) == "journals/x/A1"
            @test C.json_get_bibkey(json, 2) == "conf/y/B2"
            f = joinpath(dir, "titles.txt")
            open(f, "w") do io
                redirect_stdout(io) do
                    C.dblp_print_titles(json, 2)
                end
            end
            @test read(f, String) == "1: Title A\n2: Title B\n"
        end
    end

    @testset "export_citations to an IOBuffer (bib download stubbed)" begin
        reset_citations!()
        Core.eval(C, :(dblp_bib_record(k::Union{String,SubString{String}}) = "@article{DBLP:" * k * ",}\n"))
        C.__citation_list["DBLP:journals/cacm/Kernighan73"] = ""
        C.__citation_list["zafeirakis polyhedral"] = "DBLP:conf/stub/zp"
        io = IOBuffer()
        Base.invokelatest(C.export_citations, io)
        s = String(take!(io))
        @test occursin("@article{DBLP:journals/cacm/Kernighan73,}", s)
        @test occursin("@article{DBLP:conf/stub/zp,}", s)
        @test count("@article", s) == 2

        # bib keys of other sources than DBLP and arXiv are not supported: find_citation returns nothing
        @test C.find_citation("MR:1234567") === nothing
        @test C.find_citation("arXiv:not-an-id") === nothing
        # query or bib key (concept-placement pass: one test for resolve_queries and find_citation)
        @test C._is_query("zafeirakis polyhedral") && !C._is_query("DBLP:conf/stub/zp")
        # an unresolved query is not exported (resolve_queries must be called first): skipped with
        # a warning (a KeyError until the review of 2026)
        reset_citations!()
        C.__citation_list["unresolved query"] = ""
        io = IOBuffer()
        @test_logs (:warn, r"not resolved.*unresolved query") C.export_citations(io)
        @test isempty(take!(io))
        @test C.find_citation("unresolved query") === nothing
        reset_citations!()
    end

    @testset "resolve_queries: a query without a DBLP key (lookup mocked)" begin
        # review of 2026: dblp_query returns `nothing` when DBLP has no hit (or the search is not
        # reachable); resolve_queries stopped there with a MethodError ("DBLP:" * nothing) and
        # export_citations then failed with a KeyError. Now such a query is skipped with a
        # warning, the others are resolved and exported.
        reset_citations!()
        Core.eval(C, :(dblp_query(q::String) = occursin("no hit", q) ? nothing : "conf/stub/" * replace(q, " " => "_")))
        Core.eval(C, :(dblp_bib_record(k::Union{String,SubString{String}}) = "@article{DBLP:" * k * ",}\n"))
        C.__citation_list["a query with no hit"] = ""
        C.__citation_list["zafeirakis polyhedral"] = ""
        C.__citation_list["DBLP:journals/cacm/Kernighan73"] = ""
        @test_logs (:warn, r"no key.*a query with no hit") Base.invokelatest(C.resolve_queries)
        @test C.__citation_list["a query with no hit"] == ""
        @test C.__citation_list["zafeirakis polyhedral"] == "DBLP:conf/stub/zafeirakis_polyhedral"
        io = IOBuffer()
        @test_logs (:warn, r"not resolved.*a query with no hit") Base.invokelatest(C.export_citations, io)
        s = String(take!(io))
        @test count("@article", s) == 2
        @test occursin("@article{DBLP:conf/stub/zafeirakis_polyhedral,}", s)
        @test Base.invokelatest(C.find_citation, "a query with no hit") === nothing
        reset_citations!()
    end

    @testset "fetch_bibtex, bibtex_from_record (record lookups stubbed)" begin
        # from docs/citations.jl (concept-placement pass): a BibTeX entry from the dblp
        # knowledge graph when dblp.org does not serve its .bib export
        rec = Dict{String,Any}("title" => "A Title", "year" => "2015", "type" => "article",
                               "authors" => ["A. One", "B. Two"], "journal" => "J. Stub",
                               "volume" => "7", "pages" => "1-10", "doi" => "10.1/x")
        bib = C.bibtex_from_record("journals/stub/OneT15", rec)
        @test startswith(bib, "@article{DBLP:journals/stub/OneT15,")
        @test occursin("author    = {A. One and B. Two},", bib)
        @test occursin("journal   = {J. Stub},", bib) && occursin("pages     = {1--10},", bib)
        @test occursin("url       = {https://dblp.org/rec/journals/stub/OneT15},", bib)
        @test endswith(bib, "}\n")
        conf = C.bibtex_from_record("conf/stub/X20", Dict{String,Any}("title" => "T", "year" => "2020",
                                    "type" => "inproceedings", "authors" => ["C"], "venue" => "ISSAC"))
        @test startswith(conf, "@inproceedings{DBLP:conf/stub/X20,") && occursin("booktitle = {ISSAC},", conf)
        @test C.SPARQL_ENDPOINT == "https://sparql.dblp.org/sparql"
        # DBLP's own export first (dblp_bib_record is stubbed above), the knowledge graph otherwise
        @test Base.invokelatest(C.fetch_bibtex, "journals/cacm/Kernighan73") == "@article{DBLP:journals/cacm/Kernighan73,}\n"
        Core.eval(C, :(dblp_bib_record(k::Union{String,SubString{String}}) = "<html>challenge</html>"))
        Core.eval(C, :(sparql_record(k::AbstractString) = $rec))
        @test Base.invokelatest(C.fetch_bibtex, "journals/stub/OneT15") == bib
        Core.eval(C, :(sparql_record(k::AbstractString) = nothing))
        @test Base.invokelatest(C.fetch_bibtex, "journals/stub/none") === nothing
    end

    # canned responses of arXiv's API (https://export.arxiv.org/api/query?id_list=…, fetched
    # 2026-11): a preprint with a DOI and a journal reference, an old-style identifier; a preprint
    # without; an unknown identifier (a feed without entry)
    atom_maldacena = raw"""
    <?xml version='1.0' encoding='UTF-8'?>
    <feed xmlns:opensearch="http://a9.com/-/spec/opensearch/1.1/" xmlns:arxiv="http://arxiv.org/schemas/atom" xmlns="http://www.w3.org/2005/Atom">
      <id>https://arxiv.org/api/T2gNOq6l0vN2lWVu3b5Wl2ufmVM</id>
      <title>arXiv Query: search_query=&amp;id_list=hep-th/9711200v3&amp;start=0&amp;max_results=1</title>
      <updated>2026-11-21T16:41:02Z</updated>
      <opensearch:itemsPerPage>1</opensearch:itemsPerPage>
      <opensearch:totalResults>1</opensearch:totalResults>
      <opensearch:startIndex>0</opensearch:startIndex>
      <entry>
        <id>http://arxiv.org/abs/hep-th/9711200v3</id>
        <title>The Large N Limit of Superconformal Field Theories and
      Supergravity</title>
        <updated>1998-01-22T15:42:41Z</updated>
        <link href="https://arxiv.org/abs/hep-th/9711200v3" rel="alternate" type="text/html"/>
        <link href="https://arxiv.org/pdf/hep-th/9711200v3" rel="related" type="application/pdf" title="pdf"/>
        <summary>We show that the large $N$ limit of certain conformal field theories in various dimensions include in their Hilbert space a sector describing supergravity on the product of Anti-deSitter spacetimes, spheres and other compact manifolds.</summary>
        <category term="hep-th" scheme="http://arxiv.org/schemas/atom"/>
        <published>1997-11-27T23:53:13Z</published>
        <arxiv:comment>20 pages, harvmac, v2: section on AdS_2 corrected, references added</arxiv:comment>
        <arxiv:primary_category term="hep-th"/>
        <arxiv:journal_ref>Adv.Theor.Math.Phys.2:231-252,1998</arxiv:journal_ref>
        <author>
          <name>Juan M. Maldacena</name>
        </author>
        <arxiv:doi>10.1023/A:1026654312961</arxiv:doi>
        <link rel="related" href="https://doi.org/10.1023/A:1026654312961" title="doi"/>
      </entry>
    </feed>
    """
    atom_breuer = raw"""
    <?xml version='1.0' encoding='UTF-8'?>
    <feed xmlns:opensearch="http://a9.com/-/spec/opensearch/1.1/" xmlns:arxiv="http://arxiv.org/schemas/atom" xmlns="http://www.w3.org/2005/Atom">
      <id>https://arxiv.org/api/QJ8R5RuXLv1e15cGJiEvOUOp6oo</id>
      <title>arXiv Query: search_query=&amp;id_list=1501.07773&amp;start=0&amp;max_results=1</title>
      <updated>2026-11-21T16:40:25Z</updated>
      <entry>
        <id>http://arxiv.org/abs/1501.07773v1</id>
        <title>Polyhedral Omega: A New Algorithm for Solving Linear Diophantine Systems</title>
        <updated>2015-01-30T13:50:31Z</updated>
        <link href="https://arxiv.org/abs/1501.07773v1" rel="alternate" type="text/html"/>
        <summary>Polyhedral Omega is a new algorithm for solving linear Diophantine systems (LDS) &amp; more.</summary>
        <category term="math.CO" scheme="http://arxiv.org/schemas/atom"/>
        <category term="cs.SC" scheme="http://arxiv.org/schemas/atom"/>
        <category term="math.NT" scheme="http://arxiv.org/schemas/atom"/>
        <published>2015-01-30T13:50:31Z</published>
        <arxiv:comment>49 pages, 17 figures</arxiv:comment>
        <arxiv:primary_category term="math.CO"/>
        <author>
          <name>Felix Breuer</name>
        </author>
        <author>
          <name>Zafeirakis Zafeirakopoulos</name>
          <arxiv:affiliation>Gebze Technical University</arxiv:affiliation>
        </author>
      </entry>
    </feed>
    """
    atom_unknown = raw"""
    <?xml version='1.0' encoding='UTF-8'?>
    <feed xmlns:opensearch="http://a9.com/-/spec/opensearch/1.1/" xmlns:arxiv="http://arxiv.org/schemas/atom" xmlns="http://www.w3.org/2005/Atom">
      <id>https://arxiv.org/api/x</id>
      <title>arXiv Query: search_query=&amp;id_list=2301.99999&amp;start=0&amp;max_results=1</title>
      <opensearch:totalResults>0</opensearch:totalResults>
    </feed>
    """
    atom_error = raw"""
    <feed xmlns="http://www.w3.org/2005/Atom">
      <entry>
        <id>http://arxiv.org/api/errors#incorrect_id_format_for_1234</id>
        <title>Error</title>
        <summary>incorrect id format for 1234</summary>
        <updated>2026-11-21T00:00:00-05:00</updated>
        <published>2026-11-21T00:00:00-05:00</published>
      </entry>
    </feed>
    """

    @testset "arXiv keys (arxiv.jl)" begin
        @test :arxiv_key in names(C)
        @test C.arxiv_key("arXiv:2301.12345") == "2301.12345"
        @test C.arxiv_key("arXiv:2301.12345v2") == "2301.12345v2"
        @test C.arxiv_key("arXiv:0704.0001") == "0704.0001"            # 4-digit numbers, 2007–2014
        @test C.arxiv_key("arXiv:1501.07773") == "1501.07773"
        @test C.arxiv_key("arXiv:math/0601001") == "math/0601001"      # old style
        @test C.arxiv_key("arXiv:math/0601001v2") == "math/0601001v2"
        @test C.arxiv_key("arXiv:math.AG/0601001") == "math.AG/0601001"
        @test C.arxiv_key("arXiv:hep-th/9711200v3") == "hep-th/9711200v3"
        @test C.arxiv_key(SubString("xx arXiv:1501.07773", 4)) == "1501.07773"
        for bad in ("arXiv:", "arXiv:2301.123", "arXiv:2301.123456", "arXiv:23011.2345",
                    "arXiv:2301.12345v", "arXiv:2301.12345 ", "arXiv:2301.12345\n", "arXiv:math/060100",
                    "arXiv:Math/0601001", "arXiv:math.ag/0601001", "arXiv:https://arxiv.org/abs/2301.12345",
                    "arxiv:2301.12345", "2301.12345", "DBLP:journals/corr/BreuerZ15", "a query")
            @test C.arxiv_key(bad) === nothing
        end
        # the source of a key, by its prefix
        @test C.citation_source("DBLP:journals/cacm/Kernighan73") === :DBLP
        @test C.citation_source("arXiv:2301.12345v2") === :arXiv
        @test C.citation_source("arXiv:math/0601001") === :arXiv
        @test C.citation_source("arXiv:bad") === nothing
        @test C.citation_source("zafeirakis polyhedral") === nothing
        @test C.citation_source("MR:1234567") === nothing
        @test C.ARXIV_API == "https://export.arxiv.org/api/query"
        @test C.ARXIV_DELAY >= 3
        @test !occursin('@', C.ARXIV_USER_AGENT)                       # generic, no contact data
    end

    @testset "arXiv BibTeX entries from canned Atom feeds" begin
        d = C.arxiv_record(atom_maldacena)
        @test d["id"] == "hep-th/9711200v3"
        @test d["title"] == "The Large N Limit of Superconformal Field Theories and Supergravity"
        @test d["authors"] == ["Juan M. Maldacena"]
        @test d["year"] == "1997"                                       # <published>, not <updated>
        @test d["primary_category"] == "hep-th"
        @test d["doi"] == "10.1023/A:1026654312961"
        @test d["journal_ref"] == "Adv.Theor.Math.Phys.2:231-252,1998"
        bib = C.bibtex_from_arxiv("hep-th/9711200", d)
        @test startswith(bib, "@article{arXiv:hep-th/9711200,\n")       # journal reference: @article
        @test occursin("  author        = {Juan M. Maldacena},\n", bib)
        @test occursin("  journal       = {Adv.Theor.Math.Phys.2:231-252,1998},\n", bib)
        @test occursin("  year          = {1997},\n", bib)
        @test occursin("  eprint        = {hep-th/9711200},\n", bib)
        @test occursin("  archivePrefix = {arXiv},\n", bib)
        @test occursin("  primaryClass  = {hep-th},\n", bib)
        @test occursin("  doi           = {10.1023/A:1026654312961},\n", bib)
        @test occursin("  url           = {https://arxiv.org/abs/hep-th/9711200},\n", bib)
        @test endswith(bib, "}\n")

        b = C.arxiv_record(atom_breuer)
        @test b["authors"] == ["Felix Breuer", "Zafeirakis Zafeirakopoulos"]   # affiliation ignored
        @test b["primary_category"] == "math.CO" && b["year"] == "2015"
        @test !haskey(b, "doi") && !haskey(b, "journal_ref") && b["comment"] == "49 pages, 17 figures"
        bib2 = Base.invokelatest(C.arxiv_bib_record, "1501.07773v1"; atom = id -> atom_breuer)
        @test bib2 == C.bibtex_from_arxiv("1501.07773v1", b)
        @test startswith(bib2, "@misc{arXiv:1501.07773v1,\n")            # no journal reference: @misc
        @test occursin("  author        = {Felix Breuer and Zafeirakis Zafeirakopoulos},\n", bib2)
        @test occursin("  title         = {Polyhedral Omega: A New Algorithm for Solving Linear Diophantine Systems},\n", bib2)
        @test occursin("  eprint        = {1501.07773v1},\n", bib2) && !occursin("journal", bib2)
        @test occursin("  url           = {https://arxiv.org/abs/1501.07773v1},\n", bib2)
        # the key of the entry is the citation key, as the regex of docs/citations.jl reads it
        @test match(r"^@\w+\s*\{\s*([^,\s]+)\s*,"m, bib2)[1] == "arXiv:1501.07773v1"

        # unknown identifiers, error entries, no answer
        @test C.arxiv_record(atom_unknown) === nothing
        @test C.arxiv_record(atom_error) === nothing
        @test C.arxiv_bib_record("2301.99999"; atom = id -> atom_unknown) === nothing
        @test C.arxiv_bib_record("2301.99999"; atom = id -> nothing) === nothing

        # XML entities, TeX special characters, unbalanced braces
        @test C._xml_text("  A &amp; B &lt;C&gt; &#233;t&#xE9;\n   x ") == "A & B <C> été x"
        @test C._bibtex_value("A & B, 50% #1") == "A \\& B, 50\\% \\#1"
        @test C._bibtex_value("already \\& escaped") == "already \\& escaped"
        @test C._bibtex_value("The {SL}(2) case of \$x^{2}\$") == "The {SL}(2) case of \$x^{2}\$"
        @test C._bibtex_value("unbalanced } brace {") == "unbalanced  brace "
    end

    @testset "arXiv keys in find_citation, bibtex_entry (lookups stubbed)" begin
        # session-local stub of the network request: a canned feed for every identifier
        Core.eval(C, :(arxiv_atom(id::AbstractString) = $atom_breuer))
        @test Base.invokelatest(C.find_citation, "arXiv:1501.07773") ==
              C.bibtex_from_arxiv("1501.07773", C.arxiv_record(atom_breuer))
        reset_citations!()
        C.__citation_list["arXiv:1501.07773"] = ""
        C.__citation_list["DBLP:journals/cacm/Kernighan73"] = ""
        Core.eval(C, :(dblp_bib_record(k::Union{String,SubString{String}}) = "@article{DBLP:" * k * ",}\n"))
        io = IOBuffer()
        Base.invokelatest(C.export_citations, io)
        s = String(take!(io))
        @test occursin("@misc{arXiv:1501.07773,", s) && occursin("@article{DBLP:journals/cacm/Kernighan73,}", s)
        reset_citations!()
        # bibtex_entry: by the prefix of the key; DBLP keys through fetch_bibtex as before
        @test Base.invokelatest(C.bibtex_entry, "arXiv:1501.07773") ==
              C.bibtex_from_arxiv("1501.07773", C.arxiv_record(atom_breuer))
        @test Base.invokelatest(C.bibtex_entry, "DBLP:journals/cacm/Kernighan73") ==
              Base.invokelatest(C.fetch_bibtex, "journals/cacm/Kernighan73") ==
              "@article{DBLP:journals/cacm/Kernighan73,}\n"
        @test C.bibtex_entry("a query") === nothing && C.bibtex_entry("MR:1234567") === nothing
        Core.eval(C, :(arxiv_atom(id::AbstractString) = nothing))         # arXiv not reachable
        @test Base.invokelatest(C.bibtex_entry, "arXiv:1501.07773") === nothing
    end

    @testset "the documentation's bibliography: DBLP and arXiv keys (docs/citations.jl, canned fetcher)" begin
        doc_citations = normpath(joinpath(@__DIR__, "..", "..", "docs", "citations.jl"))
        if !isfile(doc_citations)
            @test_skip isfile(doc_citations)
        else
            D = Module(:DocCitations)
            Core.eval(D, :(include(x) = Base.include($D, x)))
            Base.include(D, doc_citations)        # update_bibliography! needs no Documenter
            mktempdir(@__DIR__; prefix = "tmp_citation_") do dir
                bib = joinpath(dir, "refs.bib")
                write(bib, "@article{DBLP:journals/cacm/Kernighan73,\n  title = {T},\n}\n")
                fetched = String[]
                canned(key) = (push!(fetched, key);
                               key == "arXiv:1501.07773" ? C.bibtex_from_arxiv("1501.07773", C.arxiv_record(atom_breuer)) :
                               key == "DBLP:conf/stub/X20" ? "@inproceedings{DBLP:conf/stub/X20,\n  title = {X},\n}\n" :
                               nothing)
                keys = ["DBLP:journals/cacm/Kernighan73", "DBLP:conf/stub/X20", "arXiv:1501.07773",
                        "arXiv:2301.99999", "arXiv:bad", "a query"]
                resolved, unresolved = Base.invokelatest(D.update_bibliography!, bib, keys; fetch = canned)
                @test resolved == ["DBLP:journals/cacm/Kernighan73", "DBLP:conf/stub/X20", "arXiv:1501.07773"]
                @test unresolved == ["arXiv:2301.99999", "arXiv:bad", "a query"]
                @test fetched == ["DBLP:conf/stub/X20", "arXiv:1501.07773", "arXiv:2301.99999"]   # only the missing bib keys
                @test Base.invokelatest(D.bibtex_keys, bib) ==
                      ["DBLP:journals/cacm/Kernighan73", "DBLP:conf/stub/X20", "arXiv:1501.07773"]
                # a second run fetches nothing: every bib key is cached in the file
                empty!(fetched)
                r2, u2 = Base.invokelatest(D.update_bibliography!, bib, keys[1:3]; fetch = canned)
                @test r2 == keys[1:3] && isempty(u2) && isempty(fetched)
            end
        end
    end

    @testset "network functions (skipped: need dblp.org)" begin
        # dblp_query(q)          : HTTP GET dblp search API (+ interactive readline when >1 hit).
        #                          On 0 hits it warned with the undefined variable `citation`
        #                          (fixed in the concept-placement pass: `query_key`).
        # dblp_bib_record(key)   : HTTP GET https://dblp.org/rec/<key>.bib
        # dblp_get_bibfile(j, i) : HTTP GET <hit url>.bib
        @test_skip C.dblp_query("zafeirakis polyhedral") isa String
        @test_skip C.dblp_bib_record("journals/cacm/Kernighan73") isa String
        @test_skip C.dblp_get_bibfile(Dict(), 1) isa String
        # arxiv_atom(id)         : HTTP GET https://export.arxiv.org/api/query?id_list=<id>
        #                          (requests at least ARXIV_DELAY seconds apart)
        @test_skip C.arxiv_atom("1501.07773") isa String
        @test_skip startswith(C.arxiv_bib_record("1501.07773"), "@misc{arXiv:1501.07773,")
    end

    @testset "citations in Julia sources, by function (sources.jl)" begin
        mktempdir(@__DIR__; prefix = "tmp_citation_") do dir
            src = joinpath(dir, "code.jl")
            write(src, """
            # a comment with cite("not a call")
            using Something
            cite("top level")
            \"\"\"
                f(x)
            a docstring mentioning cite("in a docstring")
            \"\"\"
            function f(x)
                cite("DBLP:journals/cacm/Kernighan73")
                return x + 1
            end
            g(x) = (cite("short form"); x)
            h(x::T) where {T} = begin
                cite("where form")
                x
            end
            M.k(x) = cite("qualified name")
            (p::Callable)(x) = Citation.cite("functor")
            module Outer
                module Inner
                    function nested()
                        cite("in a nested module"); cite("twice")
                    end
                end
                function outer(y)
                    s = "cite(\\"in a string\\")"
                    map(y) do z
                        cite("in a do block")
                    end
                end
            end
            function anon()
                map(x -> cite("in an anonymous function"), 1:2)
            end
            function noname end
            """)
            cs = C.citations_in_file(src)
            @test cs isa Vector{C.SourceCitation}
            keys_found = [c.key for c in cs]
            @test keys_found == ["top level", "DBLP:journals/cacm/Kernighan73", "short form",
                                 "where form", "qualified name", "functor", "in a nested module",
                                 "twice", "in a do block", "in an anonymous function"]
            @test !("not a call" in keys_found) && !("in a docstring" in keys_found) &&
                  !("in a string" in keys_found)
            byfunc = Dict(c.key => c.func for c in cs)
            @test byfunc["top level"] === nothing
            @test byfunc["DBLP:journals/cacm/Kernighan73"] == "f"
            @test byfunc["short form"] == "g"
            @test byfunc["where form"] == "h"
            @test byfunc["qualified name"] == "M.k"
            @test byfunc["functor"] == "Callable"
            @test byfunc["in a nested module"] == "nested" && byfunc["twice"] == "nested"
            @test byfunc["in a do block"] == "outer"
            @test byfunc["in an anonymous function"] == "anon"
            bymod = Dict(c.key => c.modules for c in cs)
            @test bymod["top level"] == String[] && bymod["in a nested module"] == ["Outer", "Inner"]
            @test bymod["in a do block"] == ["Outer"]
            @test all(c -> c.file == src, cs)
            srclines = readlines(src)
            for c in cs      # the line of the call
                @test occursin("cite(\"" * c.key * "\")", srclines[c.line])
            end
            @test C.citation_keys(cs) == sort(unique(keys_found))
            @test C.dblp_key("DBLP:journals/cacm/Kernighan73") == "journals/cacm/Kernighan73"
            @test C.dblp_key("a query") === nothing

            # a directory scan: skips the unloaded folders and tests, sorted by path
            mkpath(joinpath(dir, "sub", "test")); mkpath(joinpath(dir, "sub", "scripts"))
            write(joinpath(dir, "sub", "topic.jl"), "k(x) = cite(\"in a subfolder\")\n")
            write(joinpath(dir, "sub", "test", "runtests.jl"), "cite(\"in a test\")\n")
            write(joinpath(dir, "sub", "scripts", "s.jl"), "cite(\"in a script\")\n")
            write(joinpath(dir, "notes.txt"), "cite(\"not julia\")\n")
            all_cs = C.citations_in_directory(dir)
            @test [c.key for c in all_cs] == vcat(keys_found, ["in a subfolder"])
            @test "in a test" in [c.key for c in C.citations_in_directory(dir; exclude = ("scripts",))]
            @test isempty(C.citations_in_directory(joinpath(dir, "sub", "scripts"); exclude = ()) |>
                          x -> filter(c -> c.key != "in a script", x))
            @test_throws SystemError C.citations_in_file(joinpath(dir, "missing.jl"))
        end
    end
end
