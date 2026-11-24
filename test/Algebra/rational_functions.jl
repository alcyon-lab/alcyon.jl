# Tests of alcyon.Algebra.RationalGeneratingFunction (src/Algebra/rational_functions.jl,
# consolidation step 4): construction, sums and cancellation, products, exact evaluation (also
# at poles of single terms), lattice-point counts, conversions and their round trips.
# Authors of the tested code: Zafeirakis Zafeirakopoulos (consolidation step 4), with code from
# İsmail Tapan's Polyhedral Omega implementation (and its Symbolics.jl version) and GFPolyhedraArithmetic (Betsani and Zafeirakis
# Zafeirakopoulos); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const A = alcyon.Algebra
const AA = A.AbstractAlgebra
using alcyon.Algebra: RationalGeneratingFunction, RationalTerm, evaluate, count_lattice_points,
    to_fraction, to_expression, expression_string, nvars, nterms, has_pole, common_denominator

# the generating function of {0, 1, ..., k} as the Brion sum of its two vertex cones
segment(k) = RationalGeneratingFunction([RationalTerm(1, [0], [[1]]), RationalTerm(1, [k], [[-1]])])

@testset "RationalGeneratingFunction" begin
    @testset "construction" begin
        t = RationalTerm([[1, 0], [0, 1]], [2, -1], [[1, 0], [1, 2]])
        f = RationalGeneratingFunction([t])
        @test nvars(f) == 2 && nterms(f) == 1 && f.vars == [:x1, :x2] && eltype(f) == Int
        @test RationalTerm(3, [1, -2]).exponents == [[1, -2]]
        g = RationalGeneratingFunction([t]; vars = [:a, :b])
        @test g.vars == [:a, :b] && g != f
        @test iszero(RationalGeneratingFunction(3)) && nvars(RationalGeneratingFunction(3)) == 3
        @test_throws ArgumentError RationalTerm(1, [1], [[0]])          # 1 - x^0 = 0
        @test_throws ArgumentError RationalTerm(1, [1 // 2], [[1]])     # not an exponent vector
        @test_throws DimensionMismatch RationalGeneratingFunction([t, RationalTerm(1, [1], [[1]])])
        # equal monomials in a numerator add up, zero coefficients disappear
        h = RationalGeneratingFunction([RationalTerm([[1], [2], [1]], [1, 1, -1], [[1]])])
        @test h.terms[1].exponents == [[2]] && h.terms[1].coefficients == [1]
        # from a Dict (a Laurent polynomial) and from an alcyon polynomial
        x, y = A.Polynomials.polyvar(:x), A.Polynomials.polyvar(:y)
        p = RationalGeneratingFunction(3x^2 * y - y // 2)
        @test p.vars == [:x, :y] && evaluate(p, [2, 3]) == 3 * 4 * 3 - 3 // 2
        @test p == RationalGeneratingFunction(Dict([2, 1] => 3 // 1, [0, 1] => -1 // 2); vars = [:x, :y])
        @test one(f)([5, 7]) == 1 && iszero(zero(f))
    end

    @testset "sums, scaling, cancellation, products" begin
        s = segment(3)
        @test nterms(s) == 2
        @test iszero(s - s)
        @test iszero(s + (-1) * s)
        @test s + s == 2 * s == s * 2
        # terms with the same denominator are merged
        u = RationalGeneratingFunction([RationalTerm(1, [0], [[1]])])
        v = RationalGeneratingFunction([RationalTerm(-1, [2], [[1]])])
        w = u + v
        @test nterms(w) == 1 && w.terms[1].exponents == [[0], [2]]
        @test to_fraction(w) == to_fraction(RationalGeneratingFunction(Dict([0] => 1, [1] => 1)))
        # signed sums of cone generating functions: [0, ∞) - [3, ∞) = {0, 1, 2}
        c = RationalGeneratingFunction([RationalTerm(1, [0], [[1]])]) -
            RationalGeneratingFunction([RationalTerm(1, [3], [[1]])])
        @test count_lattice_points(c) == 3
        # products: the square [0,2]^2 as a product of two segments in different variables
        sq = RationalGeneratingFunction([RationalTerm(1, [0, 0], [[1, 0]]), RationalTerm(1, [2, 0], [[-1, 0]])]) *
             RationalGeneratingFunction([RationalTerm(1, [0, 0], [[0, 1]]), RationalTerm(1, [0, 2], [[0, -1]])])
        @test nterms(sq) == 4 && count_lattice_points(sq) == 9
        @test (1 // 2) * s isa RationalGeneratingFunction{Rational{Int}}
        @test_throws ArgumentError s + RationalGeneratingFunction([RationalTerm(1, [0], [[1]])]; vars = [:t])
    end

    @testset "exact evaluation" begin
        s = segment(3)          # 1 + x + x^2 + x^3
        for p in (2, -1 // 3, 5 // 7)
            @test s([p]) == evaluate(s, [p]) == sum(big(p)^i for i in 0:3)
        end
        # x^3/(1 - x^-1) is not defined at 0 (the sum is the polynomial, but not its terms)
        @test_throws DomainError s([0])
        @test s(2) == 15
        @test evaluate(s, [2]) isa Rational{BigInt}
        # Nemo points stay in Nemo
        q = evaluate(s, [A.Nemo.QQ(2, 3)])
        @test q isa A.Nemo.QQFieldElem && q == sum(A.Nemo.QQ(2, 3)^i for i in 0:3)
        # poles of single terms: the limit (here at x = 1, and x = -1 for a pole of order 1 of x^2)
        @test has_pole(s, [1]) && !has_pole(s, [2])
        @test evaluate(s, [1]) == 4
        e = RationalGeneratingFunction([RationalTerm([[0], [2]], [1, -1], [[2]])])   # (1 - x^2)/(1 - x^2)
        @test evaluate(e, [-1]) == 1 && evaluate(e, [1]) == 1
        # a genuine pole: 1/(1 - x) at 1
        @test_throws DomainError evaluate(RationalGeneratingFunction([RationalTerm(1, [0], [[1]])]), [1])
        # a zero coordinate with a negative exponent
        @test_throws DomainError evaluate(RationalGeneratingFunction([RationalTerm(1, [-1], [[2]])]), [0])
        # several variables, Laurent exponents, poles of order 2 cancelling (a 2D Brion sum)
        sq = RationalGeneratingFunction([RationalTerm(1, [v1, v2], [[v1 == -1 ? 1 : -1, 0], [0, v2 == -1 ? 1 : -1]])
                                         for v1 in (-1, 2) for v2 in (-1, 1)])
        @test count_lattice_points(sq) == 4 * 3
        @test evaluate(sq, [1, 2]) == 4 * (1 // 2 + 1 + 2)
        @test evaluate(sq, [2, 1]) == (1 // 2 + 1 + 2 + 4) * 3
        # symbolic coefficients (alcyon.Arithmetic.Symbolic; alcyon.Symbolic.Value until 2026)
        sv = RationalGeneratingFunction([RationalTerm(alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(2), [0], [[1]]), RationalTerm(alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(2), [3], [[-1]])])
        @test eltype(sv) <: alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}            # AffineSymbolic{QQ} (the affine subtype, 2026)
        @test count_lattice_points(sv) == alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(8)
        @test evaluate(sv, [2]) == alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(30)
    end

    @testset "conversions" begin
        S, (x1, x2) = AA.polynomial_ring(AA.QQ, ["x1", "x2"])
        f = RationalGeneratingFunction([RationalTerm([[0, 0], [1, 1]], [1, 1], [[1, 0], [1, 2]])])
        @test to_fraction(f) == (1 + x1 * x2) // ((1 - x1) * (1 - x1 * x2^2))
        S1, (y,) = AA.polynomial_ring(AA.QQ, ["x1"])
        @test to_fraction(segment(2)) == (1 + y + y^2) // one(S1)
        # given variables (AbstractAlgebra fractions here; Symbolics in test/LinearAlgebra/polyhedral_omega_symbolics.jl)
        @test to_expression(f, [x1 // one(S), x2 // one(S)]) == to_fraction(f)
        # strings
        @test expression_string(f) == "((x1^(0) * x2^(0)) + (x1^(1) * x2^(1)))/((1 - (x1^(1) * x2^(0))) * (1 - (x1^(1) * x2^(2))))"
        @test expression_string(-f) == "-(" * expression_string(f) * ")"
        @test sprint(show, f) == "(1+x1*x2)/((1-x1)*(1-x1*x2^2))"
        @test occursin("RationalGeneratingFunction{$Int}", sprint(show, MIME"text/plain"(), f))
        # (latte_string and its round trips through the LattE parser: test/Combinatorics/latte.jl,
        # since the concept-placement pass)
        g = 3 * f - RationalGeneratingFunction([RationalTerm(1, [-1, 2], [[0, -1]])])
        # value of the fraction at a point = exact evaluation
        fr = to_fraction(g)
        pt = [2 // 3, 5 // 7]
        @test AA.evaluate(AA.numerator(fr), pt) // AA.evaluate(AA.denominator(fr), pt) == evaluate(g, pt)
        # hash / == of the combined form (order of terms and factors does not matter)
        h = RationalGeneratingFunction([RationalTerm([[1, 1], [0, 0]], [1, 1], [[1, 2], [1, 0]])])
        @test h == f && hash(h) == hash(f)
    end
end

@testset "concept-placement pass: common_denominator, deprecated bindings" begin
    f = RationalGeneratingFunction([RationalTerm([[0, 0]], [1], [[1, 0], [1, 0], [0, 1]]),
                                    RationalTerm([[1, 0]], [2], [[1, 0], [1, 1]])])
    D = common_denominator(f)
    @test sort(D) == sort([[1, 0], [1, 0], [0, 1], [1, 1]])
    pt = [2 // 3, 5 // 7]
    # f = 1/((1-x)^2 (1-y)) + 2x/((1-x)(1-xy)): times the common denominator (1-x)^2 (1-y)(1-xy)
    # it is the polynomial (1 - xy) + 2x (1 - x)(1 - y)
    x, y = pt
    @test evaluate(f, pt) * prod(1 - prod(pt .^ b) for b in D) == (1 - x * y) + 2x * (1 - x) * (1 - y)
    @test isempty(common_denominator(RationalGeneratingFunction(Dict([1, 2] => 3))))
    # count_lattice_points (now alcyon.Geometry) and latte_string (now alcyon.Combinatorics)
    # keep their former alcyon.Algebra paths
    @test alcyon.Algebra.count_lattice_points === alcyon.Geometry.count_lattice_points
    @test alcyon.Algebra.latte_string === alcyon.Combinatorics.latte_string
    # the simplification by sparse interpolation moved here from alcyon.Combinatorics
    @test alcyon.Combinatorics.count_monomials === alcyon.Algebra.count_monomials
    @test alcyon.Combinatorics.laurent_polynomial === alcyon.Algebra.laurent_polynomial
    @test alcyon.Algebra.count_monomials(RationalGeneratingFunction(Dict([0] => 1, [1] => 1, [2] => 1))) == 3
end
