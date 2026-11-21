# Tests for the points of alcyon.Geometry (packages/Geometry/points.jl; the file was Point.jl
# until consolidation step 5): Point, Vertex, AbstractPoint.
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). Was test/core/geometry.jl (with the
# lines, now in lines.jl) until the concept-placement pass (2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. packages/Geometry/test/points.jl

using Test
using alcyon

@testset "alcyon.Geometry: points" begin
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
    @test isabstracttype(G.AbstractPoint)
    # concept-placement pass: Point and Vertex are the AbstractPoints (points.jl), Line an AbstractLine
    @test p isa G.AbstractPoint && G.Vertex([1, 2]) isa G.AbstractPoint
    @test (p + [1, 1, 1]).coordinates == [2, 3, 4] && (p - G.Point([1, 1, 1])) isa G.Point{Int}
end
