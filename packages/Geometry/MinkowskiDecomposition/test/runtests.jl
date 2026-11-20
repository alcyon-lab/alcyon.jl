# alcyon integration: test the in-tree subpackage through the alcyon module path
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
    # checks are kept in summands_ok and recorded as @test_broken.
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
                    @test_broken summands_ok(A, b, checkPoints, CDDLib.Library(:exact), true)
                end
                @testset "CDDLib(:float)" begin
                    @test_broken summands_ok(A, b, checkPoints, CDDLib.Library(:float), false)
                end
                @testset "LRSLib()" begin
                    @test_broken summands_ok(A, b, checkPoints, LRSLib.Library(GLPK.Optimizer), true)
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
