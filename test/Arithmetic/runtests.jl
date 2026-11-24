# Tests for alcyon.Arithmetic (src/Arithmetic): real algebraic numbers (RootOf), continued
# fractions, exact intervals and the number helpers; the symbolic values Symbolic{D}
# (symbolic.jl) and the expression utilities (expressions.jl), from alcyon.Symbolic (2026).
# Authors of the tested code: the SLV port (original Maple author not recorded), h sabri
# (RootIsolation: continued fractions, number helpers), Christina Katsamaki (PTOPO: Box2D).
# Written in consolidation step 2 (2026); continued_fractions.jl holds the former tests of
# RootIsolationBranch's AlgebraicNumber.
#
# Run with the whole alcyon test suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon
using alcyon.Arithmetic
using alcyon.Algebra.Polynomials: polyvar, UnivariatePolynomial
using alcyon.Algebra.Polynomials.RootIsolation: solve_1

const Ar = alcyon.Arithmetic

@testset "Arithmetic" begin

@testset "real algebraic numbers: comparison" begin
    x = polyvar(:x)
    sq2 = solve_1(x^2 - 2)[2]
    sq3 = solve_1(x^2 - 3)[2]
    # sqrt(2) < 3/2 < sqrt(3)
    @test compare(sq2, 3 // 2) == -1 && compare(3 // 2, sq3) == -1
    @test sq2 < 3 // 2 < sq3
    @test sq2 < sq3 && !(sq3 < sq2)
    s = sort([sq3, rootof(3 // 2), sq2])
    @test is_equal(s[1], sq2) && get_left(s[2]) == 3 // 2 && is_equal(s[3], sq3)
    # a RootOf built directly from a polynomial and an isolating interval
    a = rootof(x^2 - 2, (1, 2))
    @test is_equal(a, sq2) && !is_rational(a)
    @test get_degree(a) == 2 && get_poly(a) == x^2 - 2
    @test is_rational(rootof(7 // 3)) && get_left(rootof(7 // 3)) == 7 // 3
    # refinement keeps the number
    b = refine!(copy_rootof(a), 30)
    @test get_right(b) - get_left(b) < 1 // 10^8 && is_equal(a, b)
    @test abs(get_approximation(b) - sqrt(2)) < 1e-8
    # reorganization by concept: refinement to a given width, the width of a RootOf, and the
    # sort of real algebraic numbers (formerly _sortalg of Geometry.Curves)
    w = refine!(copy_rootof(a); width = big"1e-30")
    @test width(w) <= big"1e-30" && is_equal(w, a) && abs(get_midpoint(w)^2 - 2) < big"1e-29"
    @test width(refine!(rootof(7 // 3); width = 1 // 100)) == 0
    @test_throws ArgumentError refine!(copy_rootof(a); width = 0)
    v = sort_algebraic([sq3, 3 // 2, sq2, rootof(3 // 2)])
    @test is_equal(v[1], sq2) && v[2] == 3 // 2 && get_left(v[3]) == 3 // 2 && is_equal(v[4], sq3)
    # equal numbers with different defining polynomials
    c = solve_1(x^4 - 4x^2 + 4)[2]                    # sqrt(2) again, multiplicity 2
    @test compare(sq2, c) == 0 && get_multiplicity(c) == 2
end

@testset "real algebraic numbers: sign evaluation" begin
    x, y = polyvar(:x), polyvar(:y)
    sq2 = solve_1(x^2 - 2)[2]
    sq3 = solve_1(x^2 - 3)[2]
    # the sign of x^2 - 2 at sqrt(3) is +1, at sqrt(2) it is 0
    @test sign_at_1(x^2 - 2, sq3) == 1
    @test sign_at_1(x^2 - 2, sq2) == 0
    @test sign_at_1(x^2 - 3, sq2) == -1
    @test sign_at_1(UnivariatePolynomial([-3, 0, 1]), sq2) == -1      # a UnivariatePolynomial
    @test sign_at_1(x - 1414213562373095 // 10^15, sq2) == 1
    b = solve_1(y^2 - 3)[2]
    @test sign_at_2(x * y - 1, sq2, b) == 1                          # sqrt(6) > 1
    @test sign_at_2(x^2 * y^2 - 6, sq2, b) == 0
    @test sign_at_2(x - y, sq2, b) == -1
end

@testset "intervals and boxes" begin
    I = Interval(-1, 2)
    @test I^2 == Interval(0, 4) && I * I == Interval(-2, 4) && I + 1 == Interval(0, 3)
    @test 3 // 2 in I && !(3 in I) && width(I) == 3 && midpoint(I) == 1 // 2
    @test sgn_intvl(Interval(1, 2)) == 1 && sgn_intvl(Interval(-1, 2)) == -2
    u = UnivariatePolynomial([-2, 0, 1])
    @test ieval(u, Interval(1, 2)) == Interval(-1, 2)
    @test alcyon.Algebra.Polynomials.evaluate(u, Interval(1, 2)) == Interval(-1, 2)
    x, y = polyvar(:x), polyvar(:y)
    @test ieval(x * y + 1, Dict(:x => Interval(0, 1), :y => Interval(-1, 1))) == Interval(0, 2)
    B = Box2D([-2, -3 // 4, -5 // 4, 1 // 2])                       # Milne's box format
    @test B == Box2D(-2, -3 // 4, -5 // 4, 1 // 2)
    @test (-1, 0) in B && !((0, 0) in B)
    @test coordinates(B) == [-2, -3 // 4, -5 // 4, 1 // 2]
    @test intervals(B) == (Interval(-2, -3 // 4), Interval(-5 // 4, 1 // 2))
    @test alcyon.Geometry.PTOPO.Box2D === Box2D                     # PTOPO's box is this one
end

@testset "continued fractions of real algebraic numbers" begin
    x = polyvar(:x)
    sq2 = solve_1(x^2 - 2)[2]
    # sqrt(2) = [1; 2, 2, 2, ...]
    @test continued_fraction(sq2, 8) == [1, 2, 2, 2, 2, 2, 2, 2]
    @test continued_fraction(solve_1(x^2 - 3)[2], 7) == [1, 1, 2, 1, 2, 1, 2]
    @test continued_fraction(solve_1(x^2 - 2)[1], 4) == [-2, 1, 1, 2]           # -sqrt(2)
    @test continued_fraction(solve_1(x^3 - 2)[1], 7) == [1, 3, 1, 5, 1, 1, 4]   # 2^(1/3)
    @test continued_fraction(rootof(415 // 93), 10) == [4, 2, 6, 7]
    # the lazy ContinuedFraction of a RootOf (generator form)
    cf = ContinuedFraction(sq2)
    @test collect(Iterators.take(cf, 5)) == [1, 2, 2, 2, 2]
    @test convergents(cf)[end] == 41 // 29
    # sqrt(2) is not changed by the expansion (it works on a copy)
    @test is_equal(sq2, rootof(x^2 - 2, (1, 2)))
    # reorganization by concept: ContinuedFraction(p) of a polynomial is that of its largest
    # positive root (solve_1, then ContinuedFraction(::RootOf)); a rational root gives a finite
    # expansion; without a positive root it is an error
    U = alcyon.Algebra.Polynomials.UnivariatePolynomial
    @test collect(ContinuedFraction(U([-4, 0, 1]))) == [2]                                  # x^2 - 4
    @test collect(Iterators.take(ContinuedFraction(U([6, -5, 1]) * U([-2, 0, 1])), 3)) == [3]  # roots sqrt(2), 2, 3
    @test collect(Iterators.take(ContinuedFraction(U([-3, 0, 1]) * U([-1, 1])), 5)) == [1, 1, 2, 1, 2]   # sqrt(3) > 1
    @test_throws ArgumentError ContinuedFraction(U([1, 0, 1]))
    # getConvergents (h sabri's last two convergents) is computed by convergents
    @test getConvergents([1, 2, 3]) == [3 // 2, 10 // 7] && getConvergents([5]) == [1 // 0, 5 // 1]
    @test getConvergents([1, 2]) == convergents([1, 2]) && eltype(getConvergents([1, 2, 2])) == Rational{BigInt}
end

@testset "simplest rational between two rationals" begin
    @test simplest_rational_between(1 // 3, 1 // 2) == 1 // 2
    @test simplest_rational_between(3 // 10, 2 // 5) == 1 // 3
    @test simplest_rational_between(31 // 10, 32 // 10) == 16 // 5
    @test simplest_rational_between(-7 // 5, -4 // 3) == -4 // 3
    @test simplest_rational_between(-1, 1) == 0
    @test simplest_rational_between(2 // 3, 2 // 3) == 2 // 3
    @test simplest_rational_between(5 // 2, 7 // 2) == 3
    @test simplest_rational_between(1414 // 1000, 1415 // 1000) == 58 // 41    # a convergent-like of sqrt(2)
end

@testset "number helpers" begin
    @test gcdNumber(12, 18) == 6 && lcmNumber(4, 6) == 12 && lcmNumber([2, 3, 4]) == 12 && lcmNumber([]) == 1
    @test toIntegerCoefficients([1 // 2, 1 // 3, 2]) == [3, 2, 12]
    # concept-placement pass: the primitive integer vector (Geometry's _primitive_integer)
    @test primitive_integer_vector([1 // 2, 1 // 3, 2]) == [3, 2, 12]
    @test primitive_integer_vector([2, -4, 6]) == [1, -2, 3]
    @test primitive_integer_vector(Rational{BigInt}[-3 // 4, 0, 3 // 2]) == [-1, 0, 2]
    @test primitive_integer_vector([0, 0]) == [0, 0] && primitive_integer_vector([0, 0]) isa Vector{BigInt}
    @test primitive_integer_vector([1 // 3, 2 // 3]) isa Vector{BigInt}
    @test primitive_integer_vector(Int[]) == BigInt[]
    @test getBitSizeOfCoefficient(0) == 0 && getBitSizeOfCoefficient(8 // 3) == 4
    @test getBitSizeOfVector([1, 8 // 3, 1024]) == 10
    # reorganization by concept: serializeVector and signCount are h sabri's names in
    # RootIsolation.PolynomialUtility again; the former Arithmetic names are deprecated aliases
    PU = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility
    @test PU.serializeVector(Any[1, 2 // 3]) == "1, 2//3"
    @test PU.signCount([1, 0, -1, 2]) == 2
    @test alcyon.Arithmetic.serializeVector(Any[1, 2 // 3]) == "1, 2//3"      # deprecated alias
    @test alcyon.Arithmetic.signCount([1, 0, -1, 2]) == 2                     # deprecated alias
end

@testset "continued_fractions.jl (former RootIsolationBranch tests)" begin
    m = Module(:ArithmeticCF)
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    Base.include(m, joinpath(@__DIR__, "continued_fractions.jl"))
end

# the symbolic values Symbolic{D} and the expression utilities (2026, from the dissolved
# alcyon.Symbolic: test/Symbolic/runtests.jl and expressions.jl), each in its own module
for f in ("symbolic.jl", "expressions.jl", "integer_valued.jl")
    m = Module(Symbol("Arithmetic_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/Arithmetic/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end

end
