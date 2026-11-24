# Tests for the polynomial types of alcyon.Algebra.Polynomials (src/Algebra/Polynomials):
# UnivariatePolynomial, MultivariatePolynomial, their rings, operations and conversions;
# polynomial_family.jl: the family Polynomial{C,E,V}, SparsePolynomial, RationalFunction (2026).
# Written in consolidation step 2 (2026); the expected values of the SLV-derived operations
# (prem, resultant, subresultants, StHa) are those of the SLV port's tests.
# Authors of the tested code: the SLV port (original Maple author not recorded) and Zafeirakis
# Zafeirakopoulos (consolidation step 2); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.
#
# Run with the whole alcyon test suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# (the root-isolation algorithms are tested in RootIsolation/runtests.jl)

using Test
using alcyon
using alcyon.Algebra.Polynomials
const P = alcyon.Algebra.Polynomials
const Nemo = P.Nemo
const AA = P.AbstractAlgebra
const PJ = P.PolynomialsJL
const Al = alcyon.Algebra

@testset "Algebra.Polynomials" begin

@testset "multivariate arithmetic" begin
    x, y = polyvar(:x), polyvar(:y)
    @test x isa MultivariatePolynomial && x isa MultivariatePolynomial{Nemo.QQMPolyRingElem,Al.QQ}
    @test (x + 1)^3 == x^3 + 3x^2 + 3x + 1
    @test (x + y)^2 == x^2 + 2x * y + y^2
    @test x + y == y + x && hash(x + y) == hash(y + x)
    @test x - x == 0 && iszero(x - x) && isone(x^0)
    @test 2x / 4 == x // 2 == (1 // 2) * x
    @test degree(x^2 * y + y^3) == 3 && degree(x^2 * y + y^3, :x) == 2 && degree(x, :z) == 0
    @test degree(zero(x)) == -1 && degree(MultivariatePolynomial(5)) == 0
    @test vars(x * y + 1) == [:x, :y] && vars(MultivariatePolynomial(3)) == Symbol[]
    @test coefficients(x^2 * y + 3x + y^2, :x) == [y^2, MultivariatePolynomial(3), y]
    @test coeff(x^2 * y + 3x * y, :x, 1) == 3y
    @test lcoeff(x^2 + y * x^2, :x) == y + 1
    @test lcoeff(3x^2 + 1) == 3
    @test leading_coefficient(3x^2 * y - y) == 3
    @test constant_value(MultivariatePolynomial(3 // 2)) == 3 // 2 && isconstant(MultivariatePolynomial(1)) && !isconstant(x)
    @test from_coefficients([1, 0, 2], :t) == 2polyvar(:t)^2 + 1
    @test subs(x^2 * y + y, :x => 2) == 5y
    @test subs(x^2 + y, :x => y + 1) == y^2 + 3y + 1
    @test evaluate(x^2 + y, :x => 1, :y => 2 // 3) == 5 // 3
    @test derivative(x^3 * y + y, :x) == 3x^2 * y && derivative(x, :y) == 0
    @test ldegree(x^3 + x^2 * y, :x) == 2
end

@testset "exact division, prem, gcd, content" begin
    x, y = polyvar(:x), polyvar(:y)
    p = (x + 1)^3
    @test divide_exact(p, x + 1) == (x + 1)^2
    @test divides(p, x + 1) && !divides(p, x + 2)
    @test_throws ErrorException divide_exact(p, x + 2)
    r, m, q = prem(x^3 + 2x + 1, 2x - 1, :x)
    @test m * (x^3 + 2x + 1) == q * (2x - 1) + r
    @test degree(r, :x) < 1
    r, m, q = prem(x^2 * y + x + y, y * x + 1, :x)
    @test m * (x^2 * y + x + y) == q * (y * x + 1) + r
    @test rem_exact(x^3 + y, x - 1, :x) == y + 1
    g = gcd((x + y) * (x - 1), (x + y) * (x + 2))
    @test divide_exact(g, x + y) isa MultivariatePolynomial{Nemo.QQMPolyRingElem,Al.QQ} && degree(g) == 1
    @test lcm(x * y, x^2) == x^2 * y || lcm(x * y, x^2) == -x^2 * y
    @test content(6x^2 + 4x // 3) == 2 // 3
    @test primitive_part(6x^2 + 4) == 3x^2 + 2
    @test numer(x // 2 + y // 3) == 3x + 2y
end

# consolidation step 4: from the PTOPO port (formerly in packages/Geometry/curves.jl)
@testset "normalize, content(p, v), mgcd" begin
    x, y, z = polyvar(:x), polyvar(:y), polyvar(:z)
    @test normalize(-6x^2 // 5 + 4y // 5) == 3x^2 - 2y
    @test normalize(3x^2 - 2y) == 3x^2 - 2y
    @test normalize(-x) == x && normalize(zero(x)) == 0
    @test normalize(-7 * one(x)) == 1
    @test leading_coefficient(normalize(-2x * y + y)) > 0
    # reorganization by concept: the univariate method (formerly Arithmetic._uprim)
    @test normalize(UnivariatePolynomial([2, -4], :x)) == UnivariatePolynomial([-1, 2], :x)
    @test normalize(UnivariatePolynomial([1 // 2, -3 // 4], :x)) == UnivariatePolynomial([-2, 3], :x)
    @test iszero(normalize(zero(UnivariatePolynomial([1], :x))))
    @test content(2x * y + 4y, :x) == y
    @test content(x * y + x, :x) == y + 1
    @test content(x^2 + y, :x) == 1
    @test content(zero(x), :x) == 0
    @test mgcd((x + y) * (x - y), (x + y)^2) == x + y
    @test mgcd(-2 * (x + y) * z, 4 * (x + y) * (z + 1)) == x + y
    @test mgcd(6x * y, zero(x)) == x * y
    @test mgcd(x + 1, y + 1) == 1
    @test mgcd(x^2 - 1, (x - 1)^2) == x - 1
    # the same results as the original recursive primitive-PRS mgcd of the PTOPO port
    @test mgcd((x * y + z)^2 * (x - z), (x * y + z) * (y - 1)) == x * y + z
end

@testset "resultants, Sylvester matrix, subresultants" begin
    x, y = polyvar(:x), polyvar(:y)
    # known values (SLV tests): Res_y(x^2+y^2-1, x-y) = 2x^2 - 1
    @test resultant(x^2 + y^2 - 1, x - y, :y) == 2x^2 - 1
    @test resultant(x^2 - 2, x^2 - 3, :x) == 1
    @test resultant(x^2 - 1, x - 1, :x) == 0
    @test discriminant(x^2 + y * x + 1, :x) == y^2 - 4
    a, b = UnivariatePolynomial([-2, 0, 1]), UnivariatePolynomial([-3, 0, 1])
    @test resultant(a, b) == 1
    @test discriminant(a) == 8
    S = sylvester_matrix(a, derivative(a))
    @test S == [1 0 -2; 2 0 0; 0 2 0]
    @test P.bareiss_det(sylvester_matrix(x^2 - 2, 2x, :x)) == resultant(x^2 - 2, 2x, :x)
    # subresultants of x^3 - 2x + 1 = (x - 1)(x^2 + x - 1) and x^2 - 1 = (x - 1)(x + 1):
    # S_0 = resultant = 0, S_1 is their gcd x - 1 up to a constant
    f, g = x^3 - 2x + 1, x^2 - 1
    Ss = subresultants(f, g, :x)
    @test length(Ss) == 2 && iszero(Ss[1])
    @test divide_exact(Ss[2], x - 1) isa MultivariatePolynomial{Nemo.QQMPolyRingElem,Al.QQ} && degree(Ss[2], :x) == 1
    # the first subresultant of coprime polynomials is the resultant
    @test subresultant(x^2 - 2, x^2 - 3, 0, :x) == resultant(x^2 - 2, x^2 - 3, :x)
    # S_1 of two quadratics with a common root r: proportional to (x - r)
    @test divide_exact(subresultant((x - 2) * (x + 5), (x - 2) * (x - 7), 1, :x), x - 2) isa MultivariatePolynomial{Nemo.QQMPolyRingElem,Al.QQ}
    # univariate versions
    @test subresultants(UnivariatePolynomial([1, -2, 0, 1]), UnivariatePolynomial([-1, 0, 1]))[2] ==
          univariate(Ss[2], :x)
    # Sylvester-Habicht sequence (PRS.StHa) of x^3 - 2x + 1
    sq = PRS.StHa(f, derivative(f, :x), :x)
    @test sq[1] == f && sq[2] == 3x^2 - 2
    @test PRS.Var([1, -2, 0, 3, 4, -1]) == 3
end

@testset "square-free decomposition and factorization" begin
    x, y = polyvar(:x), polyvar(:y)
    u = UnivariatePolynomial([-2, 0, 1])                  # x^2 - 2
    sf = squarefree_factorization(u^2 * (u - 1) * 3)
    @test sf == [(u - 1, 1), (u, 2)]
    @test squarefree_part((u - 1)^3 * u^2) == (u - 1) * u
    @test is_squarefree(u * (u - 1)) && !is_squarefree(u^2)
    p = (x - 1)^2 * (x + 2)^3 * (x^2 + 1)
    sfp = squarefree_factorization(p)
    @test [k for (_, k) in sfp] == [1, 2, 3]
    @test prod(f^k for (f, k) in sfp) == p
    @test squarefree_part(p) == (x - 1) * (x + 2) * (x^2 + 1)
    @test squarefree_factorization((x - y)^2 * (x + y)) |> length == 2
    @test Set(f for (f, _) in factor(x^2 - y^2)) == Set([x - y, x + y])
    @test factor(UnivariatePolynomial([-1, 0, 0, 1])) |> length == 2      # x^3 - 1
end

@testset "univariate polynomials" begin
    u = UnivariatePolynomial([-2, 0, 1], :t)
    @test u isa UnivariatePolynomial{Nemo.QQPolyRingElem,Al.QQ} && var(u) == :t && degree(u) == 2 && coefficients(u) == [-2, 0, 1]
    @test coeff(u, 0) == -2 && leading_coefficient(u) == 1
    @test u(3) == 7 && u(1 // 2) == -7 // 4 && u(1.5) == 0.25
    @test evaluate(u, :t => 2) == 2
    @test derivative(u) == UnivariatePolynomial([0, 2], :t)
    @test divrem(u * (u + 1) + 1, u) == (u + 1, one(u))
    @test gcd(u * (u + 1), u^2) == u
    @test divide_exact(u^2, u) == u
    @test prem(UnivariatePolynomial([1, 2, 0, 1]), UnivariatePolynomial([-1, 2]))[2] == 8
    # transformations used by root isolation
    @test taylor_shift(u, 1) == UnivariatePolynomial([-1, 2, 1], :t)          # u(t + 1)
    @test scale(u, 2) == UnivariatePolynomial([-2, 0, 4], :t)                 # u(2t)
    @test reversal(UnivariatePolynomial([3, 2, -5, 1])) == UnivariatePolynomial([1, -5, 2, 3])
    @test reflection(UnivariatePolynomial([1, 2, 3])) == UnivariatePolynomial([1, -2, 3])
    @test sign_variations([1, 0, -1, -2, 3]) == 2 && sign_variations(u) == 1
    @test content(UnivariatePolynomial([2, 4 // 3])) == 2 // 3
    @test primitive_part(UnivariatePolynomial([2, 4 // 3])) == UnivariatePolynomial([3, 2])
    # mixing with multivariate polynomials and other variables
    x = polyvar(:x)
    @test u + x == x + polyvar(:t)^2 - 2
    @test (u + x) isa MultivariatePolynomial
    @test multivariate(u) == polyvar(:t)^2 - 2 && univariate(polyvar(:t)^2 - 2) == u
    @test univariate(u, :s) == UnivariatePolynomial([-2, 0, 1], :s)      # renamed variable
    @test u * 2 == 2u && u - 1 == UnivariatePolynomial([-3, 0, 1], :t)
end

# reorganization by concept: the root bounds (root_bounds.jl; h sabri's PolynomialUtility,
# the SLV port's root_bound, the copies in Arithmetic/continued_fractions.jl)
@testset "root bounds" begin
    p = UnivariatePolynomial([97995998, -3959960, 59800, -400, 1])   # as in RootIsolation/polynomial_utility.jl
    @test cauchy_bound_II(p) == 1600 && kioustelidis_bound(p) == 800
    @test cauchy_bound(UnivariatePolynomial([-6, 1, 2])) == 4      # 1 + max(6/2, 1/2)
    @test cauchy_bound(UnivariatePolynomial([5])) == 1
    q = UnivariatePolynomial([-6, 11, -6, 1])                         # roots 1, 2, 3
    lo, hi = positive_root_bounds(q)
    @test lo isa BigInt && hi isa BigInt && lo <= 1 && hi >= 3
    @test root_bound(q) == 16 && root_bound(UnivariatePolynomial([-1, 1])) == 4
    @test all(r -> abs(r) < root_bound(q) && abs(r) < cauchy_bound(q) && r <= kioustelidis_bound(q), 1:3)
end

# reorganization by concept: from the PTOPO port (Geometry/Curves/parametric_curves.jl)
@testset "normalize_fraction, mobius_substitution, complex_roots" begin
    t = polyvar(:t)
    # (t^2 - 1)/(2t + 2) = (t - 1)/2; the joint content keeps the value of the fraction
    @test normalize_fraction(t^2 - 1, 2t + 2, :t) == (t - 1, MultivariatePolynomial(2))
    @test normalize_fraction(t // 3, -(t^2) // 6, :t) == (-2 * one(t), t)
    @test normalize_fraction(6t + 4, 4t^2 + 2, :t) == (3t + 2, 2t^2 + 1)
    @test normalize_fraction(zero(t), t + 1, :t) == (0, 1)
    @test_throws ErrorException normalize_fraction(t, zero(t), :t)
    # (T - t0)^d f((t0 T + 1)/(T - t0)), the reparametrization of PTOPO, and the special cases
    f = t^2 + 3t - 1
    @test mobius_substitution(f, :t, (2, 1, 1, -2)) == (2t + 1)^2 + 3 * (2t + 1) * (t - 2) - (t - 2)^2
    @test mobius_substitution(f, :t, (2, 1, 1, -2); degree = 3) ==
          (t - 2) * mobius_substitution(f, :t, (2, 1, 1, -2))
    @test_throws ArgumentError mobius_substitution(f, :t, (2, 1, 1, -2); degree = 1)
    u = UnivariatePolynomial([-1, 3, 1], :t)
    @test mobius_substitution(u, (1, 2, 0, 1)) == taylor_shift(u, 2)
    @test mobius_substitution(u, (3, 0, 0, 1)) == scale(u, 3)
    @test mobius_substitution(u, (-1, 0, 0, 1)) == reflection(u)
    @test mobius_substitution(u, (0, 1, 1, 0)) == reversal(u)
    # Aberth-Ehrlich (numerical): the roots of x^2 + 1 and of (x - 1)(x - 2)(x + 3)
    r = complex_roots(UnivariatePolynomial([1, 0, 1]))
    @test length(r) == 2 && all(z -> abs(z^2 + 1) < 1e-60, r) && abs(sum(r)) < 1e-60
    r3 = sort(real.(complex_roots(UnivariatePolynomial([6, -7, 0, 1]))))
    @test maximum(abs.(r3 .- [-3, 1, 2])) < 1e-60
    @test isempty(complex_roots(UnivariatePolynomial([5])))
end

@testset "rings: per-ring variable sets, no global state" begin
    R, (a, b) = polynomial_ring(Al.QQ, [:a, :b])
    S, (b2, a2) = polynomial_ring(Al.QQ, [:b, :a])       # same names, other order: another ring
    @test symbols(R) == [:a, :b] && symbols(S) == [:b, :a]
    @test a == a2 && b == b2                            # equal as polynomials
    @test a + b2 == a2 + b
    @test parent(to_nemo(a)) !== parent(to_nemo(a2))
    # rings are cached: the same coefficient ring and variables give the same ring
    R2, _ = polynomial_ring(Nemo.QQ, [:a, :b])
    @test R2 == R
    # two rings with different variable names coexist; the variables are those of the ring
    T, (u, v) = polynomial_ring(Al.QQ, [:u, :v])
    @test symbols(u) == [:u, :v] && symbols(a) == [:a, :b]
    @test vars(u * a) == [:a, :u]                      # combined in the ring over the union
    @test symbols(u * a) == [:a, :b, :u, :v]
    # polyvar does not register anything: x in one ring, x in another, same polynomial
    @test polyvar(:x) == polyvar(:x) && polyvar(:x) + polyvar(:z) == polyvar(:z) + polyvar(:x)
    @test !isdefined(P, :_VARS)
    # coefficient rings: alcyon's ZZ / QQ, Nemo's, Julia's
    Z, (m,) = polynomial_ring(Al.ZZ, [:m])
    @test m isa MultivariatePolynomial{Nemo.ZZMPolyRingElem}
    @test base_ring(m) === Nemo.ZZ && base_ring(a) === Nemo.QQ
    @test (m + a) isa MultivariatePolynomial{Nemo.QQMPolyRingElem,Al.QQ}                            # ZZ and QQ combine over QQ
    @test (m // 2) isa MultivariatePolynomial{Nemo.QQMPolyRingElem,Al.QQ}
    Zu, w = polynomial_ring(Al.ZZ, :w)
    @test w isa UnivariatePolynomial{Nemo.ZZPolyRingElem} && w(3) == 3
    @test polynomial_ring(Rational{BigInt}, :w)[1] == polynomial_ring(Nemo.QQ, :w)[1]
    # a generic AbstractAlgebra coefficient ring (GF(7)) through AbstractAlgebra / Nemo
    F7 = Nemo.GF(7)
    G, (s,) = polynomial_ring(F7, [:s])
    @test (s + 6)^7 == s^7 + 6
    @test R(3) == 3 && Zu(2) == 2
    @test gens(T) == [u, v]
end

@testset "conversions" begin
    x = polyvar(:x)
    u = UnivariatePolynomial([1, -2, 3])
    # Nemo
    n = to_nemo(u)
    @test n isa Nemo.QQPolyRingElem && UnivariatePolynomial(n) == u
    @test to_nemo(x^2 + 1) isa Nemo.QQMPolyRingElem && MultivariatePolynomial(to_nemo(x^2 + 1)) == x^2 + 1
    # AbstractAlgebra (generic implementation, Rational{BigInt} coefficients)
    g = to_abstractalgebra(u)
    @test g isa AA.Generic.Poly{Rational{BigInt}} && UnivariatePolynomial(g) == u
    mg = to_abstractalgebra(x^2 * polyvar(:y) + 1 // 2)
    @test mg isa AA.Generic.MPoly{Rational{BigInt}} && MultivariatePolynomial(mg) == x^2 * polyvar(:y) + 1 // 2
    # Polynomials.jl
    pj = to_polynomials_jl(u)
    @test pj isa PJ.Polynomial{Rational{BigInt}} && pj == PJ.Polynomial([1, -2, 3])
    @test UnivariatePolynomial(PJ.Polynomial([1, -2, 3])) == u
    # reorganization by concept: the variable of a Polynomials.jl polynomial is kept
    @test UnivariatePolynomial(PJ.Polynomial([1, -2, 3], :y)) == univariate(u, :y)
    @test univariate(PJ.Polynomial([1, -2, 3], :y)) == univariate(u, :y)
    @test P._convert_like(u, PJ.Polynomial([1])) == pj && P._convert_like(u, x) === u
    @test convert(PJ.Polynomial, u) == pj
    @test to_polynomials_jl(x^2 - 1) == PJ.Polynomial([-1, 0, 1])
end

@testset "printing" begin
    x, y = polyvar(:x), polyvar(:y)
    @test string(x^2 * y - 3x + 1 // 2) == "x^2*y - 3*x + 1/2"
    @test string(zero(x)) == "0" && string(-x) == "-x"
    @test string(UnivariatePolynomial([-2, 0, 1], :t)) == "t^2 - 2"
    @test string(UnivariatePolynomial([1 // 3, -1])) == "-x + 1/3"
    @test occursin("PolynomialRing", string(polynomial_ring(Al.QQ, [:a])[1]))
end

end

# consolidation step 4: sparse interpolation (GFPolyhedraArithmetic)
include("sparse_interpolation.jl")
# 2026: the family Polynomial{C,E,V}, sparse polynomials (symbolic and negative exponents),
# rational functions
include("polynomial_family.jl")
# 2026: gcd, factorization, simplification of symbolic polynomials (Watt)
include("symbolic_factorization.jl")
# 2026: the factored forms of rational functions (:irreducible, :cyclotomic, :generating_function)
include("factored_fractions.jl")
# 2026: functional decomposition of Laurent and symbolic polynomials (Watt)
include("decomposition.jl")
