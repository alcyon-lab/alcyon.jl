# Tests for the lines of alcyon.Geometry (packages/Geometry/lines.jl; the file was Line.jl until
# consolidation step 5): Line, AbstractLine.
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). From test/core/geometry.jl
# (concept-placement pass, 2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. packages/Geometry/test/lines.jl

using Test
using alcyon

@testset "alcyon.Geometry: lines" begin
    G = alcyon.Geometry
    @test isabstracttype(G.AbstractLine)
    l = G.Line(G.Point([1, 0]), G.Point([0.0, 1.0]))
    @test l isa G.Line{Int,Float64}
    @test l.direction.coordinates == [1, 0]
    @test l.offset.coordinates == [0.0, 1.0]
    @test l isa G.AbstractLine
    l.offset = G.Point([2.0, 2.0])      # mutable
    @test l.offset.coordinates == [2.0, 2.0]
end
