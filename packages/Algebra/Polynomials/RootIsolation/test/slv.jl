# Tests for the Julia port of SLV (Maple library for real algebraic numbers);
# original author not recorded in the source files.
# Moved here in consolidation step 2 (2026) from packages/Algebra/Polynomials/SLV/test/runtests.jl
# (git mv). They test the SLV names through the alias module alcyon.Algebra.Polynomials.SLV; the
# code is now in alcyon.Algebra.Polynomials (polynomials, PRS), .RootIsolation (solve_1, solve_2,
# solve_h_2) and alcyon.Arithmetic (RootOf, compare, sign_at_1, sign_at_2, Interval).
using Test
# alcyon integration: test the in-tree subpackage through the alcyon module path
using alcyon
using alcyon.Algebra.Polynomials.SLV
using alcyon.Algebra.Polynomials.SLV: PRS

const x = polyvar(:x)
const y = polyvar(:y)

# Does the isolating interval of `a`, refined to width < 1e-40, contain the real
# number v (computed with 256-bit BigFloat, so a 1e-60 slack is used)?
function contains(a::RootOf, v; tol = big"1e-60")
    refine!(a; width = big"1e-40")          # refine! with width: reorganization by concept
    a.J[1] - tol <= v <= a.J[2] + tol
end
approx(a::RootOf) = get_midpoint(refine!(a; width = big"1e-40"))

@testset "SLV" begin

@testset "polynomial arithmetic" begin
    p = (x + 1)^3
    @test p == x^3 + 3x^2 + 3x + 1
    @test degree(p, :x) == 3
    @test divide_exact(p, x + 1) == (x + 1)^2
    @test subs(x^2 * y + y, :x => 2) == 5y
    # resultant: Res_y(x^2+y^2-1, x-y) = 2x^2 - 1
    @test resultant(x^2 + y^2 - 1, x - y, :y) == 2x^2 - 1
    @test resultant(x^2 - 2, x^2 - 3, :x) == 1
    r, m, q = prem(x^3 + 2x + 1, 2x - 1, :x)
    @test m * (x^3 + 2x + 1) == q * (2x - 1) + r
end

@testset "solve_1: univariate real root isolation" begin
    f = (x^2 - 2) * (x - 1)^2 * (3x + 1) * (x^3 - x)
    r = solve_1(f)
    @test length(r) == 6
    expected = [-sqrt(big(2)), -1, -1 // 3, 0, 1, sqrt(big(2))]
    for (a, v) in zip(r, expected)
        @test contains(a, v)
    end
    # rational roots are exact, with multiplicities
    @test is_rational(r[2]) && get_left(r[2]) == -1
    @test is_rational(r[3]) && get_left(r[3]) == -1 // 3
    @test is_rational(r[4]) && get_left(r[4]) == 0
    @test is_rational(r[5]) && get_left(r[5]) == 1 && get_multiplicity(r[5]) == 3
    @test !is_rational(r[1]) && !is_rational(r[6])

    # Wilkinson-type polynomial with known integer roots
    w = prod(x - k for k in 1:10)
    rw = solve_1(w)
    @test [get_left(a) for a in rw] == 1:10
    @test all(is_rational, rw)

    # Chebyshev T_8: roots cos((2k-1)pi/16)
    T = [MPoly(1), x]
    for n in 2:8
        push!(T, 2x * T[end] - T[end-1])
    end
    rc = solve_1(T[9])
    @test length(rc) == 8
    truth = sort([cos((2k - 1) * big(pi) / 16) for k in 1:8])
    @test all(contains(a, v) for (a, v) in zip(rc, truth))

    # non-dyadic rational root hidden inside an isolating interval
    rr = solve_1((7x - 3) * (x^2 - 3) * (x^2 + 1))
    @test length(rr) == 3
    @test is_rational(rr[2]) && get_left(rr[2]) == 3 // 7
    @test contains(rr[1], -sqrt(big(3))) && contains(rr[3], sqrt(big(3)))

    @test isempty(solve_1(x^2 + 1))
    @test isempty(solve_1(MPoly(5)))
    @test length(solve_1(x^5 - x - 1)) == 1      # one real root (≈1.1673)
    @test contains(solve_1(x^5 - x - 1)[1], big"1.1673039782614187"; tol = 1e-15)
end

@testset "sign_at_1: sign at algebraic numbers" begin
    sq2 = solve_1(x^2 - 2)[2]
    @test sign_at_1(x^2 - 2, sq2) == 0
    @test sign_at_1(x^3 - 2x, sq2) == 0
    @test sign_at_1(x - 3 // 2, sq2) == -1
    @test sign_at_1(x - 7 // 5, sq2) == 1
    @test sign_at_1(-x + 3 // 2, sq2) == 1          # negative leading coefficient
    @test sign_at_1(MPoly(-3), sq2) == -1
    @test sign_at_1(x^4 - 4x^2 + 4, sq2) == 0        # (x^2-2)^2
    # a value extremely close to 0: 1414213562373095/10^15 - sqrt(2) < 0
    @test sign_at_1(x - 1414213562373095 // 10^15, sq2) == 1
    @test sign_at_1(x - 1414213562373096 // 10^15, sq2) == -1
    # compare with high-precision floats on random polynomials
    cbrt3 = solve_1(x^3 - 3)[1]
    for f in (x^2 - x - 1, 3x^3 - 2x^2 + x - 7, x^4 - 2x^3 + x - 1 // 3, 5x - 7)
        for (a, v) in ((sq2, sqrt(big(2))), (cbrt3, cbrt(big(3))))
            val = sum(Float64(constant_value(coeff(f, :x, k))) * Float64(v)^k for k in 0:degree(f, :x))
            @test sign_at_1(f, a) == sign(val)
        end
    end
    @test sign_at_1(x - 1, 2 // 1) == 1               # rational argument
end

@testset "compare: comparison of algebraic numbers" begin
    sq2 = solve_1(x^2 - 2)[2]
    sq3 = solve_1(x^2 - 3)[2]
    cb3 = solve_1(x^3 - 3)[1]          # 1.44225 > sqrt(2) = 1.41421
    sq2b = solve_1(x^4 - 4x^2 + 4)[2]   # sqrt(2) again, multiplicity 2
    sq2c = solve_1(x^4 - 10x^2 + 1)     # ±sqrt(2) ± sqrt(3)
    @test compare(sq2, sq3) == -1
    @test compare(sq3, sq2) == 1
    @test compare(sq2, cb3) == -1
    @test compare(sq2, sq2b) == 0
    @test is_equal(sq2, sq2b)
    @test compare(sq2, 3 // 2) == -1
    @test compare(7 // 5, sq2) == -1
    @test compare(1 // 2, 1 // 3) == 1
    @test is_leq(sq2, sq2b) && is_geq(sq2, sq2b) && is_leq(sq2, sq3)
    # sqrt(3) - sqrt(2) = 0.3178 is a root of x^4 - 10x^2 + 1
    @test length(sq2c) == 4
    @test contains(sq2c[3], sqrt(big(3)) - sqrt(big(2)))
    d = solve_1(x^2 - 5 * x + 1)   # (5 ± sqrt(21))/2
    @test compare(d[1], d[2]) == -1
    @test is_in_list(sq2, [sq3, sq2b])
    @test !is_in_list(sq2, [sq3, cb3, 1 // 1])
    q = compute_rational_in_between(sq2, sq3)
    @test length(q) == 2 && all(r -> compare(sq2, r) == -1 && compare(r, sq3) == -1, q)
    q = compute_rational_in_between(1 // 1, sq2, 2)
    @test length(q) == 4 && all(r -> 1 < r && compare(r, sq2) == -1, q)
end

@testset "sign_at_2: bivariate sign evaluation" begin
    a = solve_1(x^2 - 2)[2]          # sqrt(2)
    b = solve_1(y^2 - 2)[2]          # sqrt(2) in y
    c = solve_1(y^3 - 2)[1]          # 2^(1/3)
    @test sign_at_2(x - y, a, b) == 0
    @test sign_at_2(x * y - 2, a, b) == 0
    @test sign_at_2(x^2 * y - 2y, a, b) == 0
    @test sign_at_2(x + y, a, b) == 1
    @test sign_at_2(x - y + 1 // 10^12, a, b) == 1
    @test sign_at_2(x - y - 1 // 10^12, a, b) == -1
    @test sign_at_2(x - y, a, c) == 1            # sqrt 2 > 2^(1/3)
    @test sign_at_2(x^6 - 2 * y^6, a, c) == 0    # 8 - 2*4
    @test sign_at_2(x^6 - 2 * y^6 + 1 // 10^9, a, c) == 1
    @test sign_at_2(x - y, 3 // 2, c) == 1      # rational alpha
    @test sign_at_2(x * y - 3, a, 3 // 2) == -1
end

@testset "solve_2: bivariate systems" begin
    # circle and line: (±1/sqrt2, ±1/sqrt2)
    s = solve_2([x^2 + y^2 - 1, x - y])
    @test length(s) == 2
    v = 1 / sqrt(big(2))
    @test contains(s[1][1], -v) && contains(s[1][2], -v)
    @test contains(s[2][1], v) && contains(s[2][2], v)
    for p in s
        @test sign_at_2(x^2 + y^2 - 1, p[1], p[2]) == 0
        @test sign_at_2(x - y, p[1], p[2]) == 0
    end
    # rational solutions (1,2),(2,1),(-1,-2),(-2,-1)
    s = solve_2([x^2 + y^2 - 5, x * y - 2])
    pts = [(get_left(p[1]), get_left(p[2])) for p in s]
    @test all(p -> is_rational(p[1]) && is_rational(p[2]), s)
    @test pts == [(-2, -1), (-1, -2), (1, 2), (2, 1)]
    # two solutions with the same x coordinate: (1, -1), (1, 1)
    s = solve_2([y^2 - x, x - 1])
    @test [(get_left(p[1]), get_left(p[2])) for p in s] == [(1, -1), (1, 1)]
    # circle and hyperbola: x^4 - 4x^2 + 1 = 0
    s = solve_2([x^2 + y^2 - 4, x * y - 1])
    @test length(s) == 4
    xs = sort([sqrt(2 - sqrt(big(3))), -sqrt(2 - sqrt(big(3))), sqrt(2 + sqrt(big(3))), -sqrt(2 + sqrt(big(3)))])
    for (p, xv) in zip(s, xs)
        @test contains(p[1], xv) && contains(p[2], 1 / xv)
    end
    # no real solutions
    @test isempty(solve_2([x^2 + y^2 + 1, x - y]))
    # the Milne README system: two real solutions
    s = solve_2([2x^2 + 3x * y + y^2 - 3, 4x^2 + 7y^2 + 9y])
    @test length(s) == 2
    @test abs(Float64(approx(s[1][1])) + 0.8365116977) < 1e-8
    @test abs(Float64(approx(s[2][2])) + 1.232606913) < 1e-8
end

@testset "solve_h_2" begin
    s, t = polyvar(:s), polyvar(:t)
    # associated polynomials of the nodal cubic (t^2-1, t^3-t): node at t = ±1
    h = [-(s + t), -(t^2 + t * s + s^2 - 1)]
    p, Tsol = solve_h_2(h, :s, :t)
    @test [get_left(a) for a in Tsol] == [-1, 1]
    @test sort(p) == [[1, 2], [2, 1]]
end

@testset "PRS: Sylvester-Habicht sequence and sign variations" begin
    @test PRS.Var([1, -2, 0, 3, 4, -1]) == 3
    @test PRS.Var(Int[]) == 0
    P = x^3 - 2x + 1                 # three real roots
    sq = PRS.StHa(P, derivative(P, :x), :x)
    @test sq[1] == P && sq[2] == derivative(P, :x)
    ev(c) = [constant_value(subs(f, :x => c)) for f in sq]
    @test PRS.Var(ev(-100)) - PRS.Var(ev(100)) == 3
    @test PRS.Var(ev(0)) - PRS.Var(ev(100)) == 2   # roots 0.618 and 1
    P = x^4 + 1
    sq = PRS.StHa(P, derivative(P, :x), :x)
    @test PRS.Var(ev(-100)) - PRS.Var(ev(100)) == 0
end

@testset "interval arithmetic" begin
    I = Interval(-1, 2)
    @test I^2 == Interval(0, 4)
    @test I^3 == Interval(-1, 8)
    @test I * I == Interval(-2, 4)
    @test sgn_intvl(Interval(1, 2)) == 1
    @test sgn_intvl(Interval(-1, 2)) == -2
end

end
