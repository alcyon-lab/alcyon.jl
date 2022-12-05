using MinkowskiDecomposition
using Polyhedra
using Test
include("../src/MinkowskiDecompositionPolyhedra.jl")

@testset "MinkowskiDecompositionPolyhedra" begin
    @testset "BuildPolyhedraPolytope" begin
        A = Matrix{Int}(undef, 5, 2)
        b = Array{Rational}(undef, 5)
        A[1, :] = [1, 0]
        A[2, :] = [-1, 0]
        A[3, :] = [1, 1]
        A[4, :] = [0, -1]
        A[5, :] = [-1, 1]
        b[:] = [6, -2, 11, -1, 3]

        polytope = MinkowskiDecompositionPolyhedra.BuildPolyhedraPolytope(A, b)
        points = collect(Polyhedra.points(polytope))
        lines = collect(Polyhedra.lines(polytope))
        rays = collect(Polyhedra.rays(polytope))
        @test size(points)[1] == 5
        @test (any(map(point -> point[1] == 6 && point[2] == 1, points)) &&
               any(map(point -> point[1] == 2 && point[2] == 1, points)) &&
               any(map(point -> point[1] == 2 && point[2] == 5, points)) &&
               any(map(point -> point[1] == 4 && point[2] == 7, points)) &&
               any(map(point -> point[1] == 6 && point[2] == 5, points)))
        @test size(lines)[1] == 0
        @test size(rays)[1] == 0
    end
end
