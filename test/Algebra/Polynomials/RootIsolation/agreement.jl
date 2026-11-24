# The root-isolation methods of alcyon.Algebra.Polynomials.RootIsolation agree with each other:
# Descartes (SLV port), Sturm and Vincent (h sabri) on polynomials with known roots give the same
# number of intervals, pairwise disjoint, each containing exactly one root.
# Written in consolidation step 2 (2026).
using Test
using alcyon
using alcyon.Algebra.Polynomials
using alcyon.Algebra.Polynomials.RootIsolation

const x = polyvar(:x)
const METHODS = (:descartes, :sturm, :vincent)

# (polynomial, its distinct real roots as BigFloats or exact rationals)
r2, r3 = sqrt(big(2)), sqrt(big(3))
cases = [
    ((x - 1) * (x - 2) * (x + 3), [-3, 1, 2]),
    ((x^2 - 2) * (3x + 1), Real[-r2, -1 // 3, r2]),     # Real[]: keep -1//3 exact
    (x^5 - x - 1, [big"1.1673039782614186842560458998937"]),
    (x^2 + 1, []),
    (x * (x - 1) * (x + 1) * (2x - 1), [-1, 0, 1 // 2, 1]),
    ((x - 1)^3 * (x + 2)^2, [-2, 1]),                             # repeated roots
    (x^4 - 10x^2 + 1, sort([r2 + r3, r2 - r3, -r2 + r3, -r2 - r3])),
    ((7x - 3) * (x^2 - 3), Real[-r3, 3 // 7, r3]),
    (prod(x - k for k in 1:10), collect(1:10)),                     # Wilkinson
    (x^3 - 1 // 1000, [1 // 10]),
    ((x^2 - 2) * (x^2 - 2 - 1 // 10^6), [-sqrt(2 + big(1) / 10^6), -r2, r2, sqrt(2 + big(1) / 10^6)]),
]
# Chebyshev T_8: roots cos((2k-1)pi/16)
let T = [one(x), x]
    for n in 2:8
        push!(T, 2x * T[end] - T[end-1])
    end
    push!(cases, (T[9], sort([cos((2k - 1) * big(pi) / 16) for k in 1:8])))
end

inside(r, (a, b)) = a == b ? r == a : a < r < b

@testset "agreement of $m" for m in METHODS
    for (p, roots) in cases
        ivs = real_root_intervals(p; method = m)
        @test length(ivs) == length(roots)
        @test issorted(ivs)
        # pairwise disjoint (open intervals may share an endpoint)
        @test all(i -> ivs[i][2] <= ivs[i+1][1], 1:length(ivs)-1)
        # each interval contains exactly one root and each root is in exactly one interval
        @test all(iv -> count(r -> inside(r, iv), roots) == 1, ivs)
        @test all(r -> count(iv -> inside(r, iv), ivs) == 1, roots)
    end
end

@testset "the methods agree on the number of roots" begin
    for (p, roots) in cases
        @test length(descartes(p)) == length(sturm(p)) == length(vincent(p)) == length(roots)
        @test count_real_roots(p) == length(roots)
        @test length(solve_1(p)) == length(roots)
    end
    @test_throws ArgumentError real_root_intervals(x^2 - 2; method = :newton)
    # univariate input as UnivariatePolynomial or Polynomials.jl-free constants
    @test descartes(UnivariatePolynomial([-2, 0, 1])) == descartes(x^2 - 2)
    @test isempty(descartes(MultivariatePolynomial(5)))
end
