# Tests of the functional decomposition (src/Algebra/Polynomials/decomposition.jl): Laurent
# polynomials (Watt 2009, two-ended, with g a polynomial; Kozen-Landau in the polynomial case),
# univariate symbolic polynomials (Watt, ICCSA 2008, Algorithm 1), compose, complete
# decompositions. The examples are Watt's. Written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const P = alcyon.Algebra.Polynomials
const Ar = alcyon.Arithmetic
const ZZ = alcyon.Algebra.ZZ

@testset "functional decomposition" begin
    @testset "Laurent polynomials" begin
        X = P.sparse_polyvar(:X; exponents = ZZ)
        # Watt 2009, Example 1
        f = X^4 + 4X^3 + 4X^2 + 6X + 3 - 20X^-1 + 9X^-2 - 30X^-3 + 25X^-4
        g, h = P.decompose(f)
        @test g == X^2 + 1 && h == X^2 + 2X + 3X^-1 - 5X^-2
        @test P.compose(g, h) == f
        coeffs, h2 = P.laurent_decompose(f, 2)
        @test coeffs == [1, 0, 1] && h2 == h
        @test P.laurent_decompose(f, 4) === nothing
        # multivariate: g univariate in Y
        a = P.sparse_polyvar(:a; exponents = ZZ); b = P.sparse_polyvar(:b; exponents = ZZ)
        F = 2a^2 * b^2 - 4b^2 + 2a^-2 * b^2 + 1
        gm, hm = P.decompose(F)
        @test hm == a * b - a^-1 * b && P.compose(gm, hm) == F && gm.vars == [:Y]
        @test P.decompose(X + X^-1) === nothing                 # indecomposable
    end

    @testset "polynomials (Kozen-Landau case), complete decompositions" begin
        x = P.sparse_polyvar(:x)
        g, h = P.decompose((x^2 + x)^3 + 1)
        @test g == x^3 + 1 && h == x^2 + x
        cd = P.complete_decomposition(((x^2 + x)^3 + 1)^2)
        @test length(cd) == 3 && foldr(P.compose, cd) == ((x^2 + x)^3 + 1)^2
        @test P.decompose(x^5 + x + 1) === nothing             # prime degree, not x^5 ∘ …
    end

    @testset "symbolic polynomials (Watt, Algorithm 1)" begin
        X = P.sparse_polyvar(:X; exponents = Ar.Symbolic{ZZ})
        f = 2X^Ar.Symbolic{ZZ}(:(n^2 + n)) - 4X^Ar.Symbolic{ZZ}(:(n^2)) + 2X^Ar.Symbolic{ZZ}(:(n^2 - n)) + 1
        g, h = P.decompose(f)
        @test g == 2X^2 + 1 && h == X^Ar.Symbolic{ZZ}(:((n^2 + n) // 2)) - X^Ar.Symbolic{ZZ}(:((n^2 - n) // 2))
        @test P.compose(g, h) == f
        @test length(P.complete_decomposition(f)) == 2
        # affine exponents: a monomial inner factor; and an outer polynomial
        x = P.sparse_polyvar(:x; exponents = Ar.AffineSymbolic{ZZ})
        n = Ar.AffineSymbolic{ZZ}(:n)
        g1, h1 = P.decompose(x^Ar.AffineSymbolic{ZZ}(:(2n)) + 3x^n + 1)
        @test h1 == x^n && g1 == x^2 + 3x + 1 && P.compose(g1, h1) == x^Ar.AffineSymbolic{ZZ}(:(2n)) + 3x^n + 1
        f2 = (x^n + x^(-n))^2 + 5
        g2, h2 = P.decompose(f2)
        @test P.compose(g2, h2) == f2 && h2 == x^n + x^(-n)
        @test P.decompose(x^n) === nothing && P.decompose(x^n + 1) === nothing
        # the result holds under evaluation
        for k in 1:4
            @test Ar.substitute(P.compose(g, h), :n => k)(big(3) // 2) == Ar.substitute(f, :n => k)(big(3) // 2)
        end
    end
end
