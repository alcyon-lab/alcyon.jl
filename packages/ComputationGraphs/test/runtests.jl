# Tests for alcyon.ComputationGraphs (packages/ComputationGraphs): computation graphs and their
# editor, by Haktan Bilgehan Dilber (alcyon-lab/alcyon.jl branch ComputationGraphs). Upstream
# has no tests; these were written for the alcyon integration (as
# packages/ComputationGraphs/CompGraphEditor/test/runtests.jl, moved here in consolidation
# step 5, when the subpackage CompGraphEditor became the topic files graphs.jl and editor.jl
# of alcyon.ComputationGraphs; alcyon.ComputationGraphs.CompGraphEditor is a deprecated alias).
#
# Run with the whole alcyon test suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#
# Tests the graph code of graphs.jl (JSON graph files -> CompGraph -> JSON / Python code) on
# the editor's own files assets/loaded/sqroot.json and assets/empty.json. Genie (a test
# dependency) is loaded, so the package extension AlcyonGenieExt is loaded and defines
# startEditor(); the web server itself is not started.

using Test
using alcyon
using Genie

const C = alcyon.ComputationGraphs
const Graphs = C.Graphs
const JSON = C.JSON

@testset "ComputationGraphs" begin
    @test isdir(C.ASSETS_DIR)
    sqroot = joinpath(C.ASSETS_DIR, "loaded", "sqroot.json")
    empty = joinpath(C.ASSETS_DIR, "empty.json")
    @test isfile(sqroot) && isfile(empty) && isfile(joinpath(C.ASSETS_DIR, "editor.html"))

    @testset "generate_graph: loaded/sqroot.json (ret = n ^ (1/2))" begin
        g = C.generate_graph(sqroot)
        @test g.names == ["n", "consta", "ret"]
        @test g.type == ["INPUT", "INPUT", "OUTPUT"]
        @test g.operation == ["null", "1/2", "POW"]
        @test Graphs.nv(g.g) == 3
        @test Set(Tuple.(Graphs.edges(g.g))) == Set([(1, 3), (2, 3)])
        # argument order of the POW node: n is the 1st operand, consta the 2nd
        @test Dict(g.precedence) == Dict("1-3" => "1", "2-3" => "2")

        @test C.graph_to_code(g) == "def graph_function(n):\n consta = 1/2\n\n ret = n ** consta \n\n return ret"
        @test JSON.parse(C.graph_to_json(g))["graph"][1:3] ==
              [Dict("name" => "n", "anno" => "ann.", "op" => "null", "type" => "INPUT"),
               Dict("name" => "consta", "anno" => "ann.", "op" => "1/2", "type" => "INPUT"),
               Dict("name" => "ret", "anno" => "ann.", "op" => "POW", "type" => "OUTPUT")]
        @test JSON.parse(C.graph_to_edges(g)) == ["1", "3", "1", "2", "3", "2", "0"]
        @test C.graph_to_str(g) == "[\"n\",\"consta\",\"ret\",\"last\"]"
        @test C.operation("POW") == "**" && C.operation("add") == "+" && C.operation("foo") == "foo"
    end

    @testset "graph_to_file round trip" begin
        g = C.generate_graph(sqroot)
        d = C.graph_to_file(g)
        @test d["metadata"]["NODES"] == "3"
        @test d["nodes"][3]["INPUTS"] == ["n", "consta"]
        mktempdir() do dir
            p = joinpath(dir, "copy.json")
            write(p, JSON.json(d))
            h = C.generate_graph(p)
            @test h.names == g.names && h.type == g.type && h.operation == g.operation
            @test collect(Graphs.edges(h.g)) == collect(Graphs.edges(g.g))
            @test Dict(h.precedence) == Dict(g.precedence)
        end
    end

    @testset "generate_graph: assets/empty.json (new graph)" begin
        e = C.generate_graph(empty)
        @test e.names == ["initial"]
        @test e.type == ["INPUT"]
        @test Graphs.nv(e.g) == 6        # metadata NODES = 6
        @test Graphs.ne(e.g) == 0
    end

    @testset "graph library and compound nodes" begin
        @test JSON.parse(C.loaded_graphs(joinpath(C.ASSETS_DIR, "loaded")))["graphs"] ==
              [Dict("name" => "sqroot.json"), Dict("name" => "last")]
        # A compound node calling the library graph assets/loaded/sqroot.json. graph_to_code
        # reads the library from the assets folder, whatever the working directory is.
        comp = """{"metadata":{"NAME":"c","NODES":"3"},"nodes":[
          {"NODE_TYPE":"INPUT","OPNAME":"null","NAME":"x","ANNOTATION":"ann.","INPUTS":[],"TARGETS":[{"TARGET":"s","NUMBER":"n"}]},
          {"NODE_TYPE":"COMPOUND","OPNAME":"sqroot.json","NAME":"s","ANNOTATION":"ann.","INPUTS":["x"],"TARGETS":[{"TARGET":"y","NUMBER":"-1"}]},
          {"NODE_TYPE":"OUTPUT","OPNAME":"null","NAME":"y","ANNOTATION":"ann.","INPUTS":["s"],"TARGETS":[]}]}"""
        mktempdir() do dir
            p = joinpath(dir, "compound.json")
            write(p, comp)
            code = cd(() -> C.graph_to_code(C.generate_graph(p)), dir)
            @test startswith(code, "def graph_function(x):")
            @test occursin(" s = sqroot(n = x )", code)
            @test occursin("def sqroot(n):\n consta = 1/2\n\n ret = n ** consta", code)
        end
    end

    @testset "startEditor: package extension AlcyonGenieExt" begin
        @test !isdefined(C, :Genie)      # the module itself does not load Genie
        ext = Base.get_extension(alcyon, :AlcyonGenieExt)
        @test ext isa Module
        @test length(methods(C.startEditor)) == 1
        @test parentmodule(first(methods(C.startEditor))) === ext
    end

    @testset "deprecated alias module CompGraphEditor (consolidation step 5)" begin
        D = C.CompGraphEditor
        @test D isa Module && D.startEditor === C.startEditor && D.generate_graph === C.generate_graph
        @test D.EDITOR_DIR == C.ASSETS_DIR
        @test all(n -> isdefined(D, n), names(D))
        @test occursin("Deprecated", string(Base.Docs.doc(Base.Docs.Binding(C, :CompGraphEditor))))
    end
end
