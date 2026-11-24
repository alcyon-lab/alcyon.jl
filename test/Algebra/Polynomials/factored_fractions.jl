# Tests of the factored forms of rational functions (src/Algebra/Polynomials/factored_fractions.jl):
# factor(r; form) with the forms :irreducible, :cyclotomic, :generating_function, simplify of a
# factored rational function, cyclotomic polynomials of monomials. Mostly affine exponents (the
# generating functions of Polyhedral Omega with a symbolic right-hand side). Written for alcyon
# (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const P = alcyon.Algebra.Polynomials
const Ar = alcyon.Arithmetic
const ZZ = alcyon.Algebra.ZZ

# r and s agree under several evaluations of the parameters, at several points
function agree(r, s, vals, pts)
    all(vals) do v
        a, b = Ar.substitute(r, v), Ar.substitute(s, v)
        all(pt -> a(pt...) == b(pt...), pts)
    end
end

@testset "factored rational functions" begin
    x = P.sparse_polyvar(:x; exponents = Ar.AffineSymbolic{ZZ}); y = P.sparse_polyvar(:y; exponents = Ar.AffineSymbolic{ZZ})
    n, m = Ar.AffineSymbolic{ZZ}(:n), Ar.AffineSymbolic{ZZ}(:m)
    vals = [Dict(:n => 2, :m => 3), Dict(:n => 3, :m => 1), Dict(:n => 1, :m => 0)]
    pts = [(:x => big(3) // 2, :y => big(5) // 7), (:x => big(-2), :y => big(1) // 3)]

    @testset "cyclotomic polynomials of monomials" begin
        @test P.cyclotomic_kind(x^n - 1)[1] == 1 && P.cyclotomic_kind(x^n + 1)[1] == 2
        @test P.cyclotomic_kind(x^Ar.AffineSymbolic{ZZ}(:(2n)) + x^n + 1)[1] == 3
        @test P.cyclotomic_kind(x^Ar.AffineSymbolic{ZZ}(:(2n)) - x^n + 1)[1] == 6
        @test P.cyclotomic_kind(1 - x^n)[1] == 1                  # -Φ_1(x^n)
        @test P.cyclotomic_kind(x^Ar.AffineSymbolic{ZZ}(:(2n + 1)) + x)[1] == 2      # x · Φ_2(x^(2n))
        @test P.cyclotomic_kind(x^n * y^m - 1)[1] == 1            # Φ_1(x^n y^m)
        @test P.cyclotomic_kind(x^n + 2) === nothing && P.cyclotomic_kind(x^n + 2y) === nothing
        @test P.cyclotomic_kind(x^n + y)[1] == 2                  # y · Φ_2(x^n y^-1): monomials are units
    end

    r = x^n // (1 - x^n) + 1 // (1 - x^Ar.AffineSymbolic{ZZ}(:(2n))) + x^m // ((1 - x^n) * (1 - y))
    @testset "the three forms; simplify" begin
        for form in (:irreducible, :cyclotomic, :generating_function)
            F = P.factor(r; form)
            @test F isa P.FactoredRationalFunction && F.form === form
            S = P.simplify(F)
            @test S.form === form
            @test agree(r, P.RationalFunction(F), vals, pts)
            @test agree(r, P.RationalFunction(S), vals, pts)
            @test sum(last, S.den) < sum(last, F.den)                  # common factors cancelled
            @test occursin(form === :generating_function ? "(1 - x^(2n))" : form === :cyclotomic ? "Φ_" : "(x^n - 1)", sprint(show, S))
        end
        @test_throws ArgumentError P.factor(r; form = :partial_fractions)
        # the generating-function form: binomials 1 - x^a and the expanded numerator
        gf = P.generating_function_form(P.simplify(P.factor(r; form = :generating_function)))
        @test Set(gf.binomials) == Set([(1 - x^Ar.AffineSymbolic{ZZ}(:(2n)), 1), (1 - y, 1)]) && isempty(gf.others)
        D = prod(g^k for (g, k) in gf.binomials)
        @test agree(r, gf.numerator // D, vals, pts)
        # the cyclotomic form
        cf = P.cyclotomic_form(P.simplify(P.factor(r; form = :cyclotomic)))
        @test Set(k for (k, _, _) in cf.den if k !== nothing) == Set([(1, x^n), (2, x^n), (1, y)])
    end

    @testset "binomial covering, non-cyclotomic factors, NN exponents" begin
        # 1 / ((1 + x^n)(1 + x^n + x^(2n))): binomials 1 - x^(6n) cover Φ_2, Φ_3 (with Φ_1, Φ_6 in
        # the numerator)
        q = 1 // ((1 + x^n) * (1 + x^n + x^Ar.AffineSymbolic{ZZ}(:(2n))))
        gf = P.generating_function_form(P.factor(q; form = :generating_function))
        @test gf.binomials == [(1 - x^Ar.AffineSymbolic{ZZ}(:(6n)), 1)]
        @test agree(q, gf.numerator // (1 - x^Ar.AffineSymbolic{ZZ}(:(6n))), vals, pts)
        # a non-cyclotomic factor stays
        q2 = 1 // ((x^n + 2) * (1 - x^n))
        gf2 = P.generating_function_form(P.factor(q2; form = :generating_function))
        @test gf2.others == [(x^n + 2, 1)] && gf2.binomials == [(1 - x^n, 1)]
        # Nemo-backed polynomials, exponents in NN
        u = P.UnivariatePolynomial([0, 1])
        S = P.simplify(P.factor((u^6 - 1) // ((u^2 - 1) * (u^3 + 1)); form = :generating_function))
        gf3 = P.generating_function_form(S)
        @test length(gf3.binomials) == 1 && occursin("1 - x^2", string(gf3.binomials[1][1]))
        @test occursin("1 - x^3", string(gf3.numerator)) || occursin("-x^3 + 1", string(gf3.numerator))
    end
end
