# Tests of the Minkowski decomposition (MinkowskiDecomposition, İsmail Tapan; GPL-3.0):
# packages/Geometry/minkowski_decomposition.jl, chamber_complex.jl, polyhedra_backend.jl.
# This file was MinkowskiDecomposition's test/runtests.jl (moved with git mv in consolidation
# step 3); the old API is still reached through the deprecated alias module
# alcyon.Geometry.MinkowskiDecomposition. New tests (alcyon's Polytope, known decompositions,
# chamber complex) at the end.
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

# alcyon integration: VisualizeDecomposition lives in the package extension AlcyonGLMakieExt
# (ext/AlcyonGLMakieExt.jl), loaded only with GLMakie. GLMakie is not installed on the test
# machine (too heavy), so the extension is untested; only check that its file parses and that
# alcyon does not load GLMakie.
@testset "VisualizeDecomposition (GLMakie extension, untested)" begin
    @test !isdefined(MinkowskiDecomposition, :GLMakie)
    @test Base.get_extension(alcyon, :AlcyonGLMakieExt) === nothing
    @test isempty(methods(VisualizeDecomposition))
    haserror(ex) = ex isa Expr && (ex.head in (:error, :incomplete) || any(haserror, ex.args))
    ast = Meta.parseall(read(joinpath(pkgdir(alcyon), "ext", "AlcyonGLMakieExt.jl"), String))
    @test !haserror(ast)
    @test any(ex -> Meta.isexpr(ex, :module) && ex.args[2] === :AlcyonGLMakieExt, ast.args)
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
    @testset "chamber complex" begin
        cc = G.chamber_complex(square)                # cones in the space R^4 of right-hand sides
        @test length(cc) == 1 && cc[1] isa G.Polyhedron
        @test G.ambient_dimension(cc[1]) == 4 && G.dim(cc[1]) == 2
        @test G.vertices(cc[1]) == [[0, 0, 0, 0]] && isempty(G.lines(cc[1]))
        @test sort(G.rays(cc[1])) == [[0, 1, 0, 0], [1, 0, 0, 0]]
        A = [-1 0; 0 -1; 1 0; 0 1; 1 1]               # a square with a cut corner (pentagon)
        cc = G.chamber_complex(A)
        @test length(cc) == 1 && G.dim(cc[1]) == 3 && length(G.rays(cc[1])) == 3
        # the same as the Polyhedra.jl version
        @test G.Polyhedron(ChamberComplex(A)[1]) == cc[1]
    end
end
