# Tests for the Citation subpackage (packages/Citation, submodule alcyon.Citation): cite your code inside your code (DBLP backend).
# Original author: Abdullah Küsgülü
#
# Run from the repository root:   test/jl.sh --project=. packages/Citation/test/runtests.jl
#
# OFFLINE ONLY. Nothing here contacts dblp.org:
#  * dblp_query, dblp_bib_record and dblp_get_bibfile do HTTP requests; they are not called.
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

        # non-DBLP bib keys are not supported: find_citation returns nothing
        @test C.find_citation("arXiv:1234.5678") === nothing
        # query or bib key (concept-placement pass: one test for resolve_queries and find_citation)
        @test C._is_query("zafeirakis polyhedral") && !C._is_query("DBLP:conf/stub/zp")
        # an unresolved query cannot be exported (resolve_queries must be called first)
        reset_citations!()
        C.__citation_list["unresolved query"] = ""
        @test_throws KeyError C.export_citations(IOBuffer())
        reset_citations!()
    end

    @testset "fetch_bibtex, bibtex_from_record (record lookups stubbed)" begin
        # from doc/citations.jl (concept-placement pass): a BibTeX entry from the dblp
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

    @testset "network functions (skipped: need dblp.org)" begin
        # dblp_query(q)          : HTTP GET dblp search API (+ interactive readline when >1 hit).
        #                          On 0 hits it warned with the undefined variable `citation`
        #                          (fixed in the concept-placement pass: `query_key`).
        # dblp_bib_record(key)   : HTTP GET https://dblp.org/rec/<key>.bib
        # dblp_get_bibfile(j, i) : HTTP GET <hit url>.bib
        @test_skip C.dblp_query("zafeirakis polyhedral") isa String
        @test_skip C.dblp_bib_record("journals/cacm/Kernighan73") isa String
        @test_skip C.dblp_get_bibfile(Dict(), 1) isa String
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
