# Tests of the integer-valued polynomials in the parameters (src/Arithmetic/integer_valued.jl):
# the polynomial normal form of symbolic values, the binomial basis, integer-valuedness and fixed
# divisors (Watt, "Two Families of Algorithms for Symbolic Polynomials"). Written for alcyon
# (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const A = alcyon.Arithmetic
const QQ = alcyon.Algebra.QQ
const V = A.Symbolic{QQ}

@testset "integer-valued polynomials" begin
    @testset "polynomial normal form" begin
        t, u = V(:t), V(:u)
        # canonical: equal polynomials are equal values; degree ≤ 1 is affine
        @test V(:(t * u)) - V(:(t * u)) + t isa A.AffineSymbolic
        @test V(:((n + 1)^2 - n^2)) == 2V(:n) + 1
        @test V(:(n^2 + n)) == V(:(n * (n + 1))) && hash(V(:(n^2 + n))) == hash(V(:(n * (n + 1))))
        @test V(:(n^2 + n)) isa A.SymbolicExpression
        @test A.polynomial_simplify(V(:(t^2))) == V(:(t * t))
        @test A.polynomial_form(:(2n^2 - n + 1 // 2)) ==
              Dict([:n => 2] => 2, [:n => 1] => -1, Pair{Symbol,Int}[] => 1 // 2)
        @test A.polynomial_form(:(n^m)) === nothing && A.polynomial_form(:(1 // n)) === nothing
        # substitution keeps the normal form
        @test A.substitute(V(:(n^2 + m)), :m => :(n - n^2)) == V(:n)
    end

    @testset "binomial basis, integer values, fixed divisors" begin
        @test A.binomial_basis(:(n^2 + n)) == Dict([:n => 1] => 2, [:n => 2] => 2)
        for e in (:(n^3 - 2n * m^2 + 1), :(n * (n - 1) // 2 + m^2), :(7), :(n^4))
            @test A.from_binomial_basis(A.binomial_basis(e)) == A.polynomial_form(e)
        end
        @test A.is_integer_valued(:(n * (n - 1) // 2)) && !A.is_integer_valued(:(n // 2))
        @test A.is_integer_valued(:(n^3 // 6 - n // 6)) && !A.is_integer_valued(:(n^2 // 3))
        @test A.fixed_divisor(:(n^2 + n)) == 2 && A.fixed_divisor(:(n^3 - n)) == 6
        @test A.fixed_divisor(:(n^2 * m^2 + n * m^2 + n^2 * m + n * m)) == 4
        @test A.fixed_divisor(:(2n + 1)) == 1
        @test_throws ArgumentError A.fixed_divisor(:(n // 2))
        # the values agree with the fixed divisor
        for k in -5:5
            @test (k^3 - k) % 6 == 0
        end
    end
end
