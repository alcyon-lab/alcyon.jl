# Tests of the continued fractions of alcyon.Arithmetic (h sabri's AlgebraicNumber, RootIsolation).
# This file was the test file of the former subpackage alcyon.Algebra.Polynomials.RootIsolationBranch
# (moved with git mv in consolidation step 2, 2026). Its tests of Sturm, Vincent, PolynomialUtility
# and of h sabri's test scripts were duplicates of those of RootIsolation (the code was
# byte-identical) and are now in packages/Algebra/Polynomials/RootIsolation/test/runtests.jl,
# which also runs the scripts against the branch's dataset generators. What remains is the
# "AlgebraicNumbers (continued fraction arithmetic)" testset, run both through the former module
# path RootIsolationBranch.AlgebraicNumber (an alias) and through alcyon.Arithmetic.

using Test
using alcyon
using Polynomials

quietly(f) = redirect_stdout(f, devnull)

const RIB = alcyon.Algebra.Polynomials.RootIsolationBranch
const Ar = alcyon.Arithmetic

@testset "AlgebraicNumbers (continued fraction arithmetic) via $(name)" for (name, A) in
        (("RootIsolationBranch.AlgebraicNumber", RIB.AlgebraicNumber), ("alcyon.Arithmetic", Ar))
    CF = A.ContinuedFraction
    c = CF(528, 173)
    A.compute(c)
    @test c.convergents == [3, 19, 4, 2]
    @test A.to_rational(CF(528, 173)) == 528//173
    @test A.to_rational(CF(-3, 4)) == -3//4
    @test A.to_rational(CF(7)) == 7//1
    q = quietly(() -> (A.to_rational(CF(528, 173) + CF(426, 13)),
                       A.to_rational(CF(528, 173) - CF(426, 13)),
                       A.to_rational(CF(3, 4) * CF(2, 5)),
                       A.to_rational(CF(3, 4) / CF(2, 5))))
    @test q == (528//173 + 426//13, 528//173 - 426//13, 3//10, 15//8)
    # fixed in consolidation step 2: ContinuedFraction(::Array) had a missing comma:
    # `Operation(...)nothing` was parsed as `Operation(...) * nothing` -> MethodError.
    @test (try CF([1, 2]) isa CF catch; false end)
    @test A.to_rational(CF([1, 2])) == 3 // 2
    # fixed in consolidation step 2: == compared the mutable `op` fields by identity, so two
    # equal fractions differed.
    @test CF(3, 4) == CF(3, 4)
    @test !(CF(3, 4) == CF(2, 3))
    # fixed in consolidation step 2: isZero read a non-existent field `cf.matrix`.
    @test (try quietly(() -> A.isZero(CF(0, 4))) catch; false end)
    @test !A.isZero(CF(3, 4))
    # fixed in consolidation step 2: the CF expansion of the positive root of a polynomial was
    # wrong: for x^2 - 2 it gave [0, 0, 0, ...] instead of sqrt(2) = [1; 2, 2, 2, ...]
    # (signCount was applied to the Polynomial itself, whose indexing skips the constant term).
    cp = CF(Polynomial([-2//1, 0, 1]))
    for _ in 1:5
        A.compute_next_convergent(cp)
    end
    @test cp.convergents == [1, 2, 2, 2, 2]
end

@testset "continued fractions (alcyon.Arithmetic)" begin
    x = alcyon.Algebra.Polynomials.polyvar(:x)
    U = alcyon.Algebra.Polynomials.UnivariatePolynomial
    # the positive root of x^2 - x - 1 (golden ratio) = [1; 1, 1, ...], of x^3 - 2 = [1; 3, 1, 5, 1, 1, 4, ...]
    cg = Ar.ContinuedFraction(U([-1, -1, 1]))
    @test collect(Iterators.take(cg, 6)) == [1, 1, 1, 1, 1, 1]
    c3 = Ar.ContinuedFraction(U([-2, 0, 0, 1]))
    @test collect(Iterators.take(c3, 7)) == [1, 3, 1, 5, 1, 1, 4]
    # the generator form (from the newer hsabri75/rootisolation version; it did not load:
    # `gr = CF(() -> 1)` used an undefined CF) -- fixed in consolidation step 2
    k = Ref(0)
    cf = Ar.ContinuedFraction(() -> (k[] += 1; k[] <= 4 ? 2 : nothing))
    @test collect(cf) == [2, 2, 2, 2]
    @test Ar.to_rational(cf) == 2 + 1 // (2 + 1 // (2 + 1 // 2))
    # convergents
    @test Ar.convergents([1, 2, 2, 2]) == [1, 3 // 2, 7 // 5, 17 // 12]
    @test Ar.getConvergents([1, 2, 3]) == [3 // 2, 10 // 7]
    @test Ar.continued_fraction(415 // 93) == [4, 2, 6, 7]
    @test Ar.continued_fraction(-7 // 3) == [-3, 1, 2]
    @test Ar.continued_fraction(5) == [5]
end
