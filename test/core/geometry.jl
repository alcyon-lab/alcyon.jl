# Tests for alcyon.Geometry (packages/Geometry/Geometry.jl, points.jl, lines.jl; the files were
# Point.jl, Line.jl until consolidation step 5).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/geometry.jl

using Test
using alcyon

@testset "alcyon.Geometry" begin
    G = alcyon.Geometry
    p = G.Point([1, 2, 3])
    @test p isa G.Point{Int}
    @test p.coordinates == [1, 2, 3]
    @test p.dimension == 3
    q = G.Point([1//2, 3//4])
    @test q isa G.Point{Rational{Int}} && q.dimension == 2
    # Point(::Array) accepts matrices; dimension is then the number of rows
    pm = G.Point([1 2; 3 4; 5 6])
    @test pm.dimension == 3
    @test isabstracttype(G.AbstractPoint) && isabstracttype(G.AbstractLine)
    # concept-placement pass: Point and Vertex are the AbstractPoints (points.jl), Line an AbstractLine
    @test p isa G.AbstractPoint && G.Vertex([1, 2]) isa G.AbstractPoint
    @test (p + [1, 1, 1]).coordinates == [2, 3, 4] && (p - G.Point([1, 1, 1])) isa G.Point{Int}

    l = G.Line(G.Point([1, 0]), G.Point([0.0, 1.0]))
    @test l isa G.Line{Int,Float64}
    @test l.direction.coordinates == [1, 0]
    @test l.offset.coordinates == [0.0, 1.0]
    @test l isa G.AbstractLine
    l.offset = G.Point([2.0, 2.0])      # mutable
    @test l.offset.coordinates == [2.0, 2.0]
end
