# Tests of src/LinearAlgebra/exact_linear_algebra.jl: the exact linear-algebra helpers of
# alcyon.LinearAlgebra (moved from alcyon.Geometry's cones.jl in the concept-placement pass;
# Geometry uses them for dimensions and ranks of cones, polyhedra and polytopes).
# Author of the tested code: Zafeirakis Zafeirakopoulos (consolidation step 1); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const L = alcyon.LinearAlgebra

@testset "exact linear algebra" begin
    @test L._exact(3) isa Rational{BigInt} && L._exact(3) == 3 && L._exact(0.5) == 1//2
    @test L._exact(alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(2)) == 2
    M = L._exact_matrix([1 2; 2 4])
    @test M isa Matrix{Rational{BigInt}} && M == [1 2; 2 4]
    @test L._rank(M) == 1
    @test L._rank(L._exact_matrix([1 0 0; 0 1//2 0; 1 1 0])) == 2
    @test L._rank(L._exact_matrix([0 0; 0 0])) == 0
    @test L._rank(L._exact_matrix([1 2 3; 4 5 6; 7 8 10])) == 3
    @test L._rank(L._exact_matrix(reshape([1, 2, 3], 3, 1))) == 1
    # the same functions are the ones alcyon.Geometry uses
    @test alcyon.Geometry._rank === L._rank && alcyon.Geometry._exact === L._exact
end
