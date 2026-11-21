# Tests of the Minkowski decomposition (MinkowskiDecomposition, İsmail Tapan):
# packages/Geometry/minkowski_decomposition.jl, type_cones.jl, polyhedra_backend.jl.
# This file was MinkowskiDecomposition's test/runtests.jl (moved with git mv in consolidation
# step 3); the old API is still reached through the deprecated alias module
# alcyon.Geometry.MinkowskiDecomposition. New tests (alcyon's Polytope, known decompositions;
# the methods :normal_fan and :chamber of XLVII-47) at the end. The chamber complex has its own
# tests, chamber_complex.jl (its testset here moved there in the clean-up of 2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
using alcyon
using alcyon.Geometry.MinkowskiDecomposition
using Polyhedra
using CDDLib
using LRSLib
using Test
using GLPK

testSets = [
    "2d5m" => ([
            [1 0]
            [-1 0]
            [1 1]
            [0 -1]
            [-1 1]
        ], [6, -2, 11, -1, 3], [
            [6, 1],
            [2, 1],
            [2, 5],
            [4, 7],
            [6, 5],
        ]),
    "2d6m" => ([
            [0 1]
            [-1 -1]
            [-1 0]
            [0 -1]
            [1 0]
            [1 1]
        ], [2, 1, 1, 1, 2, 3], [
            [-1, 2],
            [-1, 0],
            [0, -1],
            [2, -1],
            [2, 1],
            [1, 2],
        ]),
    "3d10m" => ([
            [0 1 1]
            [1 0 1]
            [1 0 0]
            [0 1 0]
            [0 0 -1]
            [0 0 1]
            [0 -1 0]
            [0 -1 1]
            [-1 0 0]
            [-1 0 1]
        ], [4, 4, 3, 3, 0, 2, 0, 1, 0, 1], [
            [3, 0, 1],
            [2, 1, 2],
            [3, 0, 0],
            [0, 0, 1],
            [0, 0, 0],
            [1, 1, 2],
            [0, 3, 0],
            [3, 3, 0],
            [1, 2, 2],
            [2, 2, 2],
            [0, 3, 1],
            [3, 3, 1],
        ]),
    "4d6m" => (-[
            [0 0 1 0]
            [-1 -1 -1 1]
            [-1 1 -1 -1]
            [1 0 0 0]
            [1 1 1 1]
            [-1 -1 -1 -1]
        ], [0, 1, 1, 0, -1, 3], [
            [1, 0, 0, 0],
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [1, 1, 0, 1],
            [0, 2, 0, 1],
            [0, 1, 1, 1],
            [0, 1, 0, 2]
        ]),
    "10d12m" => ([
            [-1 -1 -1 -1 -1 -1 -1 -1 9 -1]
            [-1 -1 -1 -1 -1 -1 -1 -1 -1 9]
            [-1 -1 -1 -1 -1 -1 -1 9 -1 -1]
            [-1 -1 -1 -1 -1 -1 9 -1 -1 -1]
            [-1 -1 -1 -1 -1 9 -1 -1 -1 -1]
            [-1 -1 -1 -1 9 -1 -1 -1 -1 -1]
            [-1 -1 -1 9 -1 -1 -1 -1 -1 -1]
            [-1 -1 9 -1 -1 -1 -1 -1 -1 -1]
            [-1 9 -1 -1 -1 -1 -1 -1 -1 -1]
            [9 -1 -1 -1 -1 -1 -1 -1 -1 -1]
            [1 1 1 1 1 1 1 1 1 1]
            [-1 -1 -1 -1 -1 -1 -1 -1 -1 -1]
        ], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, 11], [
            [0, 0, 0, 0, 0, 0, 0, 0, -1, 0],
            [0, 0, 0, 0, 0, 0, 0, -1, 0, 0],
            [0, 0, 0, 0, 0, 0, -1, 0, 0, 0],
            [0, 0, 0, 0, 0, -1, 0, 0, 0, 0],
            [0, 0, 0, 0, -1, 0, 0, 0, 0, 0],
            [0, 0, 0, -1, 0, 0, 0, 0, 0, 0],
            [0, 0, -1, 0, 0, 0, 0, 0, 0, 0],
            [0, -1, 0, 0, 0, 0, 0, 0, 0, 0],
            [-1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0, -1],
            [-1, -1, -1, -1, -1, -1, -1, -1, -1, -2],
            [-2, -1, -1, -1, -1, -1, -1, -1, -1, -1],
            [-1, -2, -1, -1, -1, -1, -1, -1, -1, -1],
            [-1, -1, -2, -1, -1, -1, -1, -1, -1, -1],
            [-1, -1, -1, -2, -1, -1, -1, -1, -1, -1],
            [-1, -1, -1, -1, -2, -1, -1, -1, -1, -1],
            [-1, -1, -1, -1, -1, -2, -1, -1, -1, -1],
            [-1, -1, -1, -1, -1, -1, -2, -1, -1, -1],
            [-1, -1, -1, -1, -1, -1, -1, -2, -1, -1],
            [-1, -1, -1, -1, -1, -1, -1, -1, -2, -1],
        ]
    )
]

@testset verbose = true "MinkowskiDecomposition" begin

    @testset verbose = true "BuildPolyhedraPolytope" begin
        for testSet in testSets
            setname = testSet[1]
            A, b, checkPoints = testSet[2]
            @testset verbose = true "$setname" begin
                @testset "CDDLib(:exact)" begin
                    polytope = MinkowskiDecomposition.BuildPolyhedraPolytope(A, b, CDDLib.Library(:exact))
                    points = collect(Polyhedra.points(polytope))
                    lines = collect(Polyhedra.lines(polytope))
                    rays = collect(Polyhedra.rays(polytope))
                    @test size(points, 1) == size(checkPoints, 1)
                    @test (all(map(checkPoint -> any(map(point -> point[1] == checkPoint[1] && point[2] == checkPoint[2], points)), checkPoints)))
                    @test size(lines, 1) == 0
                    @test size(rays, 1) == 0
                end
                @testset "CDDLib(:float)" begin
                    polytope = MinkowskiDecomposition.BuildPolyhedraPolytope(A, b, CDDLib.Library(:float))
                    points = collect(Polyhedra.points(polytope))
                    lines = collect(Polyhedra.lines(polytope))
                    rays = collect(Polyhedra.rays(polytope))
                    @test size(points, 1) == size(checkPoints, 1)
                    @test (all(map(checkPoint -> any(map(point -> abs(point[1] - checkPoint[1]) < 0.00001 && abs(point[2] - checkPoint[2]) < 0.00001, points)), checkPoints)))
                    @test size(lines, 1) == 0
                    @test size(rays, 1) == 0
                end
                @testset "LRSLib()" begin
                    polytope = MinkowskiDecomposition.BuildPolyhedraPolytope(A, b, LRSLib.Library(GLPK.Optimizer))
                    points = collect(Polyhedra.points(polytope))
                    lines = collect(Polyhedra.lines(polytope))
                    rays = collect(Polyhedra.rays(polytope))
                    @test size(points, 1) == size(checkPoints, 1)
                    @test (all(map(checkPoint -> any(map(point -> point[1] == checkPoint[1] && point[2] == checkPoint[2], points)), checkPoints)))
                    @test size(lines, 1) == 0
                    @test size(rays, 1) == 0
                end
            end
        end
    end

    # alcyon integration: BUG with the current Polyhedra.jl (v0.9.x): CalculateSummands -> BuildUAb ->
    # GetEnclosingHyperPlaneIndices tests `face in hyperplane` with Rational coordinates and an
    # Int hyperplane, and Polyhedra's _isapprox then throws UndefKeywordError(:tol). The original
    # checks are kept in summands_ok (they were recorded as @test_broken).
    # Fixed in consolidation step 3: GetEnclosingHyperPlaneIndices passes `tol`.
    function summands_ok(A, b, checkPoints, lib, exact)
        try
            summands = CalculateSummands(A, b, lib)
            polytope = MinkowskiDecomposition.CalculateSumOfSummands(summands, lib)
            points = collect(Polyhedra.points(polytope))
            lines = collect(Polyhedra.lines(polytope))
            rays = collect(Polyhedra.rays(polytope))
            same(point, checkPoint) = exact ? (point[1] == checkPoint[1] && point[2] == checkPoint[2]) :
                (abs(point[1] - checkPoint[1]) < 0.00001 && abs(point[2] - checkPoint[2]) < 0.00001)
            return size(points, 1) == size(checkPoints, 1) &&
                   all(map(checkPoint -> any(map(point -> same(point, checkPoint), points)), checkPoints)) &&
                   size(lines, 1) == 0 && size(rays, 1) == 0
        catch
            return false
        end
    end
    @testset verbose = true "CalculateSummands" begin
        for testSet in testSets
            setname = testSet[1]
            A, b, checkPoints = testSet[2]
            @testset verbose = true "$setname" begin
                @testset "CDDLib(:exact)" begin
                    @test summands_ok(A, b, checkPoints, CDDLib.Library(:exact), true)   # fixed in consolidation step 3
                end
                @testset "CDDLib(:float)" begin
                    @test summands_ok(A, b, checkPoints, CDDLib.Library(:float), false)   # fixed in consolidation step 3
                end
                @testset "LRSLib()" begin
                    @test summands_ok(A, b, checkPoints, LRSLib.Library(GLPK.Optimizer), true)   # fixed in consolidation step 3
                end
            end
        end
    end
end

# alcyon integration: VisualizeDecomposition's figure (GLMakie) was the package extension
# AlcyonGLMakieExt (ext/AlcyonGLMakieExt.jl), loaded only with GLMakie, which is not installed
# on the test machine (too heavy). Consolidation step 5: all visualization is in
# alcyon.Visualization; VisualizeDecomposition is a deprecated method that forwards to
# Visualization.visualize(decomposition_drawing(A, b)), which returns the drawing data when
# no plotting backend is loaded (the extension, tested in packages/Visualization/test, draws it).
@testset "VisualizeDecomposition (deprecated, forwards to alcyon.Visualization)" begin
    @test !isdefined(MinkowskiDecomposition, :GLMakie)
    @test Base.get_extension(alcyon, :AlcyonGLMakieExt) === nothing
    # (the methods were empty: a stub for the extension; now (A, b) and (A, b, lib))
    @test length(methods(VisualizeDecomposition)) == 2
    @test all(m -> parentmodule(m) === alcyon.Visualization, methods(VisualizeDecomposition))
    dd = VisualizeDecomposition([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])   # the unit square
    @test dd isa alcyon.Visualization.DecompositionDrawing
    @test length(dd.summands) == 2 && dd.polytope.dim == 2
    canon(s) = s[1] <= s[2] ? s : (s[2], s[1])
    @test Set(canon.(dd.sum.segments)) == Set(canon.(dd.polytope.segments))   # the sum is the square
    @test occursin("Deprecated", string(Base.Docs.doc(Base.Docs.Binding(alcyon.Geometry, :VisualizeDecomposition))))
end

# ---------------------------------------------------------------------------------------------
# consolidation step 3: the Minkowski decomposition on alcyon's Polytope, known decompositions
const G = alcyon.Geometry
directions(S) = (V = G.vertices(S); d = V[2] - V[1]; d .* sign(d[findfirst(!iszero, d)]))
@testset verbose = true "Minkowski decomposition of alcyon Polytopes" begin
    square = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
    hexagon = G.Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]])
    triangle = G.Polytope([[0, 0], [1, 0], [0, 1]])
    segment(u) = G.Polytope([[0, 0], u])

    @testset "square = 2 segments" begin
        S = G.indecomposable_summands(square)
        @test length(S) == 2 && all(s -> G.dim(s) == 1, S)
        @test sort(directions.(S)) == [[0, 1], [1, 0]]
        @test square == segment([1, 0]) + segment([0, 1])
        D = G.minkowski_decomposition(square)
        @test all(d -> d isa G.Polytope, D) && sum(D) == square
        @test G.isdecomposable(square)
    end
    @testset "hexagon = 3 segments (also = 2 triangles)" begin
        S = G.indecomposable_summands(hexagon)
        @test length(S) == 5
        segs = filter(s -> G.dim(s) == 1, S)
        @test sort(directions.(segs)) == [[0, 1], [1, 0], [1, 1]]
        @test count(s -> G.dim(s) == 2 && length(G.vertices(s)) == 3, S) == 2
        @test hexagon == segment([1, 0]) + segment([0, 1]) + segment([1, 1])
        @test hexagon == G.Polytope([[0, 0], [1, 0], [1, 1]]) + G.Polytope([[0, 0], [0, 1], [1, 1]])
        @test sum(G.minkowski_decomposition(hexagon)) == hexagon
        @test G.isdecomposable(hexagon)
    end
    @testset "triangle indecomposable" begin
        S = G.indecomposable_summands(triangle)
        @test length(S) == 1 && G.dim(S[1]) == 2 && length(G.vertices(S[1])) == 3
        @test !G.isdecomposable(triangle)
        @test sum(G.minkowski_decomposition(triangle)) == triangle
        @test !G.isdecomposable(G.Polytope([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]))   # simplex
    end
    @testset "H-input, float library, Polyhedra.jl input" begin
        P = G.Polytope([1 0; -1 0; 0 1; 0 -1; 1 -1; -1 1], [2, 0, 2, 0, 1, 1])   # the hexagon, in H
        @test P == hexagon
        @test length(G.indecomposable_summands(P)) == 5
        p = Polyhedra.polyhedron(Polyhedra.vrep([[0, 0], [1, 0], [0, 1], [1, 1]]), CDDLib.Library(:exact))
        s = CalculateSummands(p)                      # Polyhedra.jl objects are still accepted
        @test all(x -> x isa Polyhedra.Polyhedron, s)
        @test G.Polytope(MinkowskiDecomposition.CalculateSumOfSummands(s)) == square
        Pf = G.Polytope([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]; lib = CDDLib.Library(:float))
        @test length(G.indecomposable_summands(Pf)) == 2
        @test_throws ArgumentError G.indecomposable_summands(G.Polytope([[0, 0], [1, 1]]))   # not full-dimensional
    end
end

# ---------------------------------------------------------------------------------------------
# clean-up of 2026: the methods of XLVII-47 (alcyon-lab branch minkDecomp), ported off Oscar, for
# the type cone (`_type_cone_by`, type_cones.jl): from test/minkowski_alternatives.jl (now
# test/chamber_complex.jl). They are cross-checked with the default method on the test
# polytopes above (except the 10-dimensional one: see
# packages/Geometry/benchmarks/minkowski_methods.jl for it).
# a summand up to translation: its vertices, moved so that the smallest one is at the origin
canon(S) = (V = G.vertices(S); m = minimum(V); sort([v - m for v in V]))
@testset "minkowski_decomposition(P; method = :normal_fan / :chamber) (XLVII-47)" begin
    # was @test_broken (Oscar): the two methods of MinkowskiDecomposition.jl and
    # MinDecompChamber.jl, ported off Oscar, give the same summands as the default method
    methodSets = [
        "2d5m" => ([1 0; -1 0; 1 1; 0 -1; -1 1], [6, -2, 11, -1, 3]),
        "2d6m" => ([0 1; -1 -1; -1 0; 0 -1; 1 0; 1 1], [2, 1, 1, 1, 2, 3]),
        "3d10m" => ([0 1 1; 1 0 1; 1 0 0; 0 1 0; 0 0 -1; 0 0 1; 0 -1 0; 0 -1 1; -1 0 0; -1 0 1],
                    [4, 4, 3, 3, 0, 2, 0, 1, 0, 1]),
        "4d6m" => (-[0 0 1 0; -1 -1 -1 1; -1 1 -1 -1; 1 0 0 0; 1 1 1 1; -1 -1 -1 -1], [0, 1, 1, 0, -1, 3]),
    ]
    polytopes = [k => G.Polytope(A, b) for (k, (A, b)) in methodSets]
    append!(polytopes, [
        "square" => G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]]),
        "hexagon" => G.Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]]),
        "triangle" => G.Polytope([[0, 0], [1, 0], [0, 1]]),
        "simplex" => G.Polytope([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    ])
    @testset "$name" for (name, P) in polytopes
        base = sort(canon.(G.indecomposable_summands(P)))
        for method in (:type_cone, :normal_fan, :chamber)
            @test sort(canon.(G.indecomposable_summands(P; method))) == base
            D = G.minkowski_decomposition(P; method)
            @test all(d -> d isa G.Polytope, D) && sum(D) == P
            @test G.isdecomposable(P; method) == (length(base) > 1)
        end
    end
    # the Polyhedra.jl level: CalculateSummands(A, b; method)
    A, b = [1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0]
    @test length(G.CalculateSummands(A, b; ignoreScaling = true, method = :normal_fan)) == 2
    @test length(G.CalculateSummands(A, b; ignoreScaling = true, method = :chamber)) == 2
    @test_throws ArgumentError G.minkowski_decomposition(polytopes[1][2]; method = :nosuch)
    # every cone of the normal fan of the square: 4 rays (facets) and 4 maximal cones (vertices)
    sq = G.Polytope([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])
    nfcones = G._normal_fan_cones([1 0; -1 0; 0 1; 0 -1], sq)
    @test sort(nfcones) == [[1], [1, 3], [1, 4], [2], [2, 3], [2, 4], [3], [4]]
end
