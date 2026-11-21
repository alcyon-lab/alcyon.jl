# Tests of src/Algebra/Polynomials/sparse_interpolation.jl and determinants.jl (formerly
# sparse_determinants.jl)
# (consolidation step 4): Berlekamp–Massey and Ben-Or–Tiwari recovering small sparse
# polynomials. The GFPolyhedraArithmetic functions themselves (number_of_monomials_*,
# generating_monomials, ...) are also tested through the alias module in
# test/Combinatorics/compat.jl.
# Authors of the tested code: Betsani and Zafeirakis Zafeirakopoulos (GFPolyhedraArithmetic);
# tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
using alcyon.Algebra.Polynomials
const PP = alcyon.Algebra.Polynomials

@testset "sparse interpolation" begin
    @testset "Berlekamp–Massey" begin
        # Fibonacci: s_k = s_{k-1} + s_{k-2}
        L, Λ = berlekamp_massey([1, 1, 2, 3, 5, 8, 13, 21])
        @test L == 2 && Λ == [1, -1, -1]
        # s_k = 3 * 2^k + 5 * 7^k: minimal polynomial (z - 2)(z - 7)
        s = [3 * 2^k + 5 * 7^k for k in 1:6]
        @test minimal_polynomial(s) == [1, -9, 14]
        @test berlekamp_massey(zeros(Int, 5)) == (0, [1])
        @test berlekamp_massey([0, 0, 1])[1] == 3
        # rational sequences
        L, Λ = berlekamp_massey([(1 // 2)^k for k in 0:5])
        @test L == 1 && Λ == [1, -1 // 2]
    end

    @testset "Ben-Or–Tiwari" begin
        f(pt) = 3 * pt[1]^2 * pt[2] + 5 * pt[2]^3 + 7
        @test ben_or_tiwari(f, 2) == Dict([2, 1] => 3, [0, 3] => 5, [0, 0] => 7)
        @test ben_or_tiwari(f, 2; method = :det) == ben_or_tiwari(f, 2)
        # a Laurent polynomial with rational coefficients
        g(pt) = pt[2] // (2 * pt[1]) - 4 * pt[3]^5 + pt[1] * pt[2] * pt[3]
        @test ben_or_tiwari(g, 3) == Dict([-1, 1, 0] => 1 // 2, [0, 0, 5] => -4, [1, 1, 1] => 1)
        @test isempty(ben_or_tiwari(pt -> 0, 2))
        @test interpolation_points(3) == [2, 3, 5]
    end

    @testset "sparse_interpolation of alcyon polynomials" begin
        x, y, z = polyvar(:x), polyvar(:y), polyvar(:z)
        for p in (3x^2 * y + 5y^3 + 7, x^10 * y^3 - 2 // 3 * z + x * y * z, (x + y)^3, x^20 - 1)
            @test sparse_interpolation(p) == p
        end
        bb(pt) = pt[1]^5 * pt[2] - 2
        @test sparse_interpolation(bb, [:u, :v]) == polyvar(:u)^5 * polyvar(:v) - 2
        @test_throws ArgumentError sparse_interpolation(pt -> 1 // pt[1], [:u])
    end

    @testset "determinants of polynomial matrices" begin
        Nemo = PP.Nemo
        R, (a, b) = Nemo.polynomial_ring(Nemo.QQ, [:a, :b])
        M = [a b 1; 0 a b; 1 0 a]
        @test sparse_determinant(M, R) == Nemo.det(Nemo.matrix(R, M))
        # a vector of rows with numbers and polynomials (the form of Code/G4.jl)
        @test sparse_determinant([[1, a], [b, 2]], R) == 2 - a * b
        @test PP.SymDet([a 1; 0 b], [a, b], [2, 3]) == 6
    end
end
