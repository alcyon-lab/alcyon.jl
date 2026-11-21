# Tests of src/Combinatorics/generating_functions.jl: cone_sum (GFPolyhedraArithmetic's
# sum of simplicial cone terms). From the former generating_functions.jl tests, now
# test/Geometry/lattice_points.jl (concept-placement pass, 2026).
# Authors of the tested code: Betsani and Zafeirakis Zafeirakopoulos (GFPolyhedraArithmetic);
# tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const A = alcyon.Algebra
const C = alcyon.Combinatorics
const G = alcyon.Geometry

@testset "generating functions of sums of cones" begin
    @testset "cone_sum" begin
        # [0, 2] as the Brion sum of its two vertex cones, with explicit pieces
        pieces = [(apex = [0], rays = reshape([1], 1, 1)), (apex = [2], rays = reshape([-1], 1, 1))]
        f = C.cone_sum(pieces, 1)
        @test G.count_lattice_points(f) == 3
        @test A.evaluate(f, [2]) == 1 + 2 + 4
        @test A.laurent_polynomial(f) == A.RationalGeneratingFunction(Dict([0] => 1, [1] => 1, [2] => 1))
    end
end
