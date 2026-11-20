using MinkowskiDecomposition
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

    @testset verbose = true "CalculateSummands" begin
        for testSet in testSets
            setname = testSet[1]
            A, b, checkPoints = testSet[2]
            @testset verbose = true "$setname" begin
                @testset "CDDLib(:exact)" begin
                    summands = CalculateSummands(A, b, CDDLib.Library(:exact))
                    polytope = MinkowskiDecomposition.CalculateSumOfSummands(summands, CDDLib.Library(:exact))
                    points = collect(Polyhedra.points(polytope))
                    lines = collect(Polyhedra.lines(polytope))
                    rays = collect(Polyhedra.rays(polytope))
                    @test size(points, 1) == size(checkPoints, 1)
                    @test (all(map(checkPoint -> any(map(point -> point[1] == checkPoint[1] && point[2] == checkPoint[2], points)), checkPoints)))
                    @test size(lines, 1) == 0
                    @test size(rays, 1) == 0
                end
                @testset "CDDLib(:float)" begin
                    summands = CalculateSummands(A, b, CDDLib.Library(:float))
                    polytope = MinkowskiDecomposition.CalculateSumOfSummands(summands, CDDLib.Library(:float))
                    points = collect(Polyhedra.points(polytope))
                    lines = collect(Polyhedra.lines(polytope))
                    rays = collect(Polyhedra.rays(polytope))
                    @test size(points, 1) == size(checkPoints, 1)
                    @test (all(map(checkPoint -> any(map(point -> abs(point[1] - checkPoint[1]) < 0.00001 && abs(point[2] - checkPoint[2]) < 0.00001, points)), checkPoints)))
                    @test size(lines, 1) == 0
                    @test size(rays, 1) == 0
                end
                @testset "LRSLib()" begin
                    summands = CalculateSummands(A, b, LRSLib.Library(GLPK.Optimizer))
                    polytope = MinkowskiDecomposition.CalculateSumOfSummands(summands, LRSLib.Library(GLPK.Optimizer))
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
end