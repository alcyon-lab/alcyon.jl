# Tests for the MathData subpackage (src/MathData, submodule alcyon.MathData):
# the programming interface from Alcyon to math-data.
# Author of the tested code: Zafeirakis Zafeirakopoulos (2026); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.
#
# Run from the repository root:   test/jl.sh --project=. test/MathData/runtests.jl
#
# Local part: checked against the math-data data gathered in data/math-data/
# (DIMACS .col files and their math-data JSON conversions must agree).
# Server part: checked against a small mock math-data server started in this process
# (Flask-Security-like login form with CSRF token, session cookie, the JSON API routes).
# Nothing contacts the network outside 127.0.0.1.

using Test
using alcyon
import HTTP, JSON

const MD = alcyon.MathData
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const TP = joinpath(ROOT, "data", "math-data", "local", "third_party")

# --------------------------------------------------------------------------
# mock math-data server
# --------------------------------------------------------------------------
const CSRF = "tok123"
const SESSION = "s3cr3t"
const SAMPLE = read(joinpath(TP, "GEOM100a.col_sparse_Graph.json"), String)

loggedin(req) = occursin("session=" * SESSION, HTTP.header(req, "Cookie", ""))
loginform() = HTTP.Response(200, ["Content-Type" => "text/html"],
    """<form method="post"><input id="csrf_token" name="csrf_token" type="hidden" value="$CSRF">
       <input name="email"><input name="password" type="password"></form>""")

function handler(req::HTTP.Request)
    path = HTTP.URI(req.target).path
    if path == "/login" && req.method == "GET"
        return loginform()
    elseif path == "/login" && req.method == "POST"
        f = HTTP.queryparams(String(req.body))
        if get(f, "csrf_token", "") == CSRF && get(f, "email", "") == "a@b.c" && get(f, "password", "") == "pw"
            return HTTP.Response(302, ["Location" => "/", "Set-Cookie" => "session=$SESSION; Path=/"])
        end
        return loginform()
    elseif path == "/"
        return HTTP.Response(200, "<html>home</html>")
    end
    loggedin(req) || return HTTP.Response(302, ["Location" => "/login"])
    path == "/data/api/instances" && return HTTP.Response(200, "[abc123,def456]")   # server joins bare keys
    path == "/data/api/datastructures" && return HTTP.Response(200, """["Graph","Univariate Polynomial"]""")
    path == "/data/api/definitions" && return HTTP.Response(200, """["Integer","Rational"]""")
    path == "/data/api/definition/Integer" && return HTTP.Response(200, """{"name":"Integer","inherits":["Rational"]}""")
    path == "/data/api/pendings" && return HTTP.Response(200, """{"Datastructures":[],"Instances":["abc123"],"Formatters":[],"Datasets":[],"Formats":[]}""")
    path == "/data/api/instance/abc123" && return HTTP.Response(200, SAMPLE)
    path == "/mdl/api/validate/abc123/Graph" && return HTTP.Response(200, "true")
    return HTTP.Response(404, "not found")
end

@testset "MathData" begin

@testset "DIMACS .col reader" begin
    g = MD.read_col(joinpath(TP, "GEOM100a.col"))
    @test MD.nv(g) == 100
    @test MD.ne(g) == 1092                       # p band 100 1092
    @test !MD.isdirected(g)
    @test g.edges[1] == (1, 1) && g.edge_weights[1] == 10   # "e 1 1 10"
    @test g.edges[2] == (1, 6) && g.edge_weights[2] == 7
    @test length(g.vertex_weights) == 100 && g.vertex_weights[1] == 5   # "n 1 5"
    h = MD.read_col(joinpath(TP, "DSJC125.1g.col"))
    @test (MD.nv(h), MD.ne(h)) == (125, 736)        # p edge 125 736
    A = MD.adjacency_matrix(MD.Graph(3, false, [(1, 2), (2, 3)], nothing, nothing))
    @test A == [0 1 0; 1 0 1; 0 1 0]
    D = MD.adjacency_matrix(MD.Graph(3, true, [(1, 2), (2, 3)], [5, 7], nothing))
    @test D == [0 5 0; 0 0 7; 0 0 0]
    mktemp(@__DIR__) do f, io
        write(io, "c no problem line\n"); close(io)
        @test_throws ArgumentError MD.read_col(f)
    end
end

@testset "instances agree with the .col files (all $(length(filter(endswith(".col"), readdir(TP)))) graphs)" begin
    cols = sort(filter(endswith(".col"), readdir(TP)))
    nchecked = 0
    for c in cols
        g = MD.read_col(joinpath(TP, c))
        # undirected, unweighted sparse instance: same edge list
        f = joinpath(TP, c * "_sparse_Graph.json")
        isfile(f) || continue
        inst = MD.read_instance(f)
        @test inst.raw_type === :sparse
        gi = MD.graph(inst)
        @test MD.nv(gi) == MD.nv(g)
        @test gi.edges == g.edges
        # dense instance gives the same adjacency matrix
        fd = joinpath(TP, c * "_dense_Graph.json")
        if isfile(fd)
            @test MD.adjacency_matrix(MD.graph(MD.read_instance(fd))) ==
                  min.(MD.adjacency_matrix(MD.Graph(g.nv, false, g.edges, nothing, nothing)), 1)
        end
        nchecked += 1
    end
    @test nchecked == 67
end

@testset "weighted and directed variants" begin
    g = MD.read_col(joinpath(TP, "GEOM100a.col"))
    i1 = MD.read_instance(joinpath(TP, "GEOM100a.col_sparse_Edge and Vertex Weighted Graph.json"))
    @test i1.name == "Edge and Vertex Weighted Graph"
    g1 = MD.graph(i1)
    @test g1.edges == g.edges
    @test g1.edge_weights == g.edge_weights
    @test g1.vertex_weights == g.vertex_weights
    i2 = MD.read_instance(joinpath(TP, "GEOM100a.col_dense_Directed Vertex Weighted Graph.json"))
    g2 = MD.graph(i2)
    @test MD.isdirected(g2)
    @test g2.edge_weights === nothing
    @test g2.vertex_weights == g.vertex_weights
    # directed dense: matrix read as given
    @test MD.adjacency_matrix(g2) == [Int(x) for x in permutedims(hcat(i2.raw["edges"]...))]
    i3 = MD.read_instance(joinpath(TP, "GEOM100a.col_sparse_Edge Weighted Graph.json"))
    @test MD.graph(i3).edge_weights == g.edge_weights
    @test_throws ArgumentError MD.graph(MD.Instance(Dict("name" => "x", "raw" => Dict("dense" => Dict("coefficients" => [1, 2])))))
end

@testset "definitions and local listing" begin
    d = MD.read_definition(joinpath(ROOT, "data", "math-data", "local", "datastructures", "graph.def"))
    @test d["name"] == "Graph"
    @test haskey(d, "raw")
    t = MD.read_definition(joinpath(ROOT, "data", "math-data", "purge", "typesystem", "Integer.def"))
    @test t["name"] == "Integer" && t["inherits"] == ["Rational"]
    @test length(MD.local_instances(TP)) == 800
    @test all(endswith(".json"), MD.local_instances(TP))
end

@testset "server API client (mock server)" begin
    srv = HTTP.serve!(handler, "127.0.0.1", 0; listenany = true)
    port = HTTP.port(srv)
    try
        url = "http://127.0.0.1:$port"
        s = MD.Server(url * "/")
        @test s.url == url
        @test_throws ErrorException MD.instances(s)            # not logged in -> HTML login page
        @test_throws ErrorException MD.login!(MD.Server(url), "a@b.c", "wrong")
        @test MD.login!(s, "a@b.c", "pw") === s
        @test MD.instances(s) == ["abc123", "def456"]
        @test MD.datastructures(s) == ["Graph", "Univariate Polynomial"]
        @test MD.definitions(s) == ["Integer", "Rational"]
        @test MD.definition(s, "Integer")["inherits"] == ["Rational"]
        @test MD.pendings(s)["Instances"] == ["abc123"]
        inst = MD.instance(s, "abc123")
        @test inst isa MD.Instance
        @test MD.graph(inst).edges == MD.read_col(joinpath(TP, "GEOM100a.col")).edges
        @test MD.validate(s, "abc123", "Graph") === true
        @test_throws ErrorException MD.instance(s, "nope")       # 404
        # an existing browser session can be used instead of logging in
        s2 = MD.Server(url; session = SESSION)
        @test MD.instances(s2) == ["abc123", "def456"]
    finally
        close(srv)
    end
end

end
