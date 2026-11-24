# Tests of the gcd, factorization and simplification of symbolic polynomials
# (src/Algebra/Polynomials/symbolic_factorization.jl): Watt's extension algorithms (binomial
# basis; sparse exponents), symbolic powers of integer coefficients by a coprime basis. The
# examples are Watt's ("Two Families of Algorithms for Symbolic Polynomials", "Symbolic
# Polynomials with Sparse Exponents"). Written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const P = alcyon.Algebra.Polynomials
const Ar = alcyon.Arithmetic
const QQ, ZZ = alcyon.Algebra.QQ, alcyon.Algebra.ZZ

# p == unit · Π f^k, checked under several evaluations of the parameters
function check_factorization(p, F, vals, pts)
    q = F.unit * prod(f^k for (f, k) in F.factors; init = one(p))
    all(vals) do v
        a, b = Ar.substitute(p, v), Ar.substitute(q, v)
        all(pt -> a(pt...) == b(pt...), pts)
    end
end

@testset "symbolic polynomials: gcd, factorization, simplification" begin
    @testset "affine exponents" begin
        x = P.sparse_polyvar(:x; exponents = Ar.AffineSymbolic{ZZ}); y = P.sparse_polyvar(:y; exponents = Ar.AffineSymbolic{ZZ})
        n = Ar.AffineSymbolic{ZZ}(:n)
        F = P.factorization(x^Ar.AffineSymbolic{ZZ}(:(2n)) - 1)
        @test Set(first.(F.factors)) == Set([x^n - 1, x^n + 1]) && F.unit == 1
        @test Set(first.(P.factor(x^Ar.AffineSymbolic{ZZ}(:(2n)) - y^Ar.AffineSymbolic{ZZ}(:(2n))))) == Set([x^n - y^n, x^n + y^n])
        @test gcd(x^Ar.AffineSymbolic{ZZ}(:(2n)) - y^Ar.AffineSymbolic{ZZ}(:(2n)), x^Ar.AffineSymbolic{ZZ}(:(3n)) - y^Ar.AffineSymbolic{ZZ}(:(3n))) == x^n - y^n
        # x^n - 1 is irreducible uniformly (it factors further only for particular n)
        @test length(P.factor(x^n - 1)) == 1
        # multiplicities, square-free decomposition, a monomial unit
        p = x^Ar.AffineSymbolic{ZZ}(:(n + 3)) * (x^n - 1)^2 * (x^n + 1)
        F = P.factorization(p)
        @test check_factorization(p, F, [Dict(:n => k) for k in 1:3], [(big(2) // 1,), (big(3) // 1,)])
        @test sort(last.(F.factors)) == [1, 2]
        @test Set(P.squarefree_factorization(p)) == Set([(x^n + 1, 1), (x^n - 1, 2)])
        @test P.divide_exact(x^Ar.AffineSymbolic{ZZ}(:(2n)) - 1, x^n - 1) == x^n + 1
        @test_throws ArgumentError P.divide_exact(x^n - 1, x + 1)
    end

    @testset "integer-valued polynomial exponents (Watt's examples)" begin
        X = P.sparse_polyvar(:x; exponents = Ar.Symbolic{ZZ}); Y = P.sparse_polyvar(:y; exponents = Ar.Symbolic{ZZ})
        e(s) = Ar.Symbolic{ZZ}(s)
        # fixed divisor: n^2 + n is even, so x^(n^2 + n) - 1 is a difference of squares
        F = P.factorization(X^e(:(n^2 + n)) - 1)
        @test Set(first.(F.factors)) == Set([X^e(:(n * (n + 1) // 2)) - 1, X^e(:(n * (n + 1) // 2)) + 1])
        p = 8X^e(:(n^2+6n+4+m^2-m)) - 2X^e(:(2n^2+7n+2m*n))*Y^e(:(n^2+3n)) - 3X^e(:(n^2+3n+2m*n))*Y^e(:(n^2+3n)) + 12X^e(:(4+m^2-m+2n))
        q = 4X^e(:(n^2+4n+m^2+6m)) - 28X^e(:(n^2+8n+m^2+6m+2))*Y^e(:(4n^2-4n)) + 2X^e(:(n^2+4n)) - 14X^e(:(n^2+8n+2))*Y^e(:(4n^2-4n)) + 6X^e(:(m^2+6m)) - 42X^e(:(m^2+6m+4n+2))*Y^e(:(4n^2-4n)) - 21Y^e(:(4n^2-4n))*X^e(:(4n+2)) + 3
        g = gcd(p, q)
        @test g == X^e(:(n^2 + 4n)) + 3 // 2           # Watt: 2x^(n^2 + 4n) + 3, up to a unit
        Fb = P.factorization(p)
        Fs = P.factorization(p; method = :sparse)
        @test length(Fb.factors) == 3 && Set(Fb.factors) == Set(Fs.factors) && Fb.unit == Fs.unit
        @test (2X^e(:(n^2 + 4n)) + 3, 1) in Fb.factors
        vals = [Dict(:n => a, :m => b) for a in 1:3 for b in 1:2]
        @test check_factorization(p, Fb, vals, [(big(2) // 1, big(3) // 1), (big(1) // 2, big(5) // 1)])
        # the sparse example: the factors of the image regroup into two symbolic factors
        f = X^e(:(n^3 + n^2)) - X^e(:(n^3)) + X^e(:(n^2)) - 1
        @test Set(first.(P.factor(f; method = :sparse))) == Set([X^e(:(n^2)) - 1, X^e(:(n^3)) + 1])
        @test Set(P.factor(f; method = :sparse)) == Set(P.factor(f))
        @test gcd(f, X^e(:(n^2)) - 1; method = :sparse) == X^e(:(n^2)) - 1
        @test_throws ArgumentError P.factor(X^e(:(n // 2)) - 1)       # not integer-valued
        @test_throws ArgumentError P.factorization(p; method = :projection)
    end

    @testset "symbolic powers of integer coefficients" begin
        @test P.coprime_basis([70, 105]) == [2, 3, 35] && P.coprime_basis([16, 81, 12]) == [2, 3]
        @test P.coprime_basis([1, 7, 49]) == [7]
        Z = P.sparse_polyvar(:z; coefficients = Ar.Symbolic{QQ}, exponents = Ar.Symbolic{ZZ})
        F = P.factorization(one(Z) * Ar.Symbolic{QQ}(:(16^n)) - one(Z) * Ar.Symbolic{QQ}(:(81^m)))
        @test length(F.factors) == 3
        for v in (Dict(:n => 1, :m => 1), Dict(:n => 2, :m => 3)), (f, _) in F.factors
            @test 16^v[:n] - 81^v[:m] isa Integer
        end
        prodval(v) = prod(Ar.evaluate(Ar.substitute(first(f.terms[1]), v)) for (f, _) in F.factors)
        @test prodval(Dict(:n => 1, :m => 1)) == 16 - 81 && prodval(Dict(:n => 2, :m => 1)) == 256 - 81
    end

    @testset "simplify with the gcd" begin
        x = P.sparse_polyvar(:x; exponents = Ar.AffineSymbolic{ZZ}); y = P.sparse_polyvar(:y; exponents = Ar.AffineSymbolic{ZZ})
        n, m = Ar.AffineSymbolic{ZZ}(:n), Ar.AffineSymbolic{ZZ}(:m)
        @test P.simplify((x^Ar.AffineSymbolic{ZZ}(:(2n)) - y^Ar.AffineSymbolic{ZZ}(:(2n))) // (x^n - y^n)) == x^n + y^n
        s = P.simplify((x^Ar.AffineSymbolic{ZZ}(:(n + 1)) * y^m) // (x^n * y^Ar.AffineSymbolic{ZZ}(:(m + 2))))
        @test numerator(s) == x && denominator(s) == y^2
        X = P.sparse_polyvar(:x; exponents = Ar.Symbolic{ZZ})
        @test P.simplify((X^Ar.Symbolic{ZZ}(:(n^2 + n)) - 1) // (X^Ar.Symbolic{ZZ}(:(n * (n + 1) // 2)) - 1)) == X^Ar.Symbolic{ZZ}(:(n * (n + 1) // 2)) + 1
    end
end
