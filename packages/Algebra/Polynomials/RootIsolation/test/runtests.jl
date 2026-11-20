# Tests for alcyon.Algebra.Polynomials.RootIsolation (packages/Algebra/Polynomials/RootIsolation):
# real root isolation by h sabri, https://github.com/hsabri75/rootisolation (Julia code).
#
# Run with the whole alcyon test suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#
# Adapted from the tests of the older version of this code (RootIsolationBranch/test/runtests.jl):
# 1. Runs the upstream test files julia/Test/*.jl (julia/Test/runAllTests.jl lists them), each
#    in its own sandbox module. They include the source and benchmark files directly.
#    julia/Test/IntervalCheckTest.jl needs Oscar, which is NOT installed (too heavy for the test
#    machine): its Oscar-free tests are run, the Oscar ones are recorded as @test_broken.
# 2. Tests Sturm / Vincent real root isolation through alcyon on polynomials with known roots.
# 3. julia/src/AlgebraicNumbers/AlgebraicNumber.jl cannot be loaded (see below).
# The benchmark scripts (julia/benchmark/Performance.jl, correctness/, reports/,
# dataset/DataSetGenerator.jl), graph/ and mpsolve/ need Oscar, MPSolve, Plots, ... and are not run.

using Test
using Polynomials
using alcyon

const TESTDIR = normpath(joinpath(@__DIR__, "..", "julia", "Test"))
const DATADIR = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "..", "data", "rootisolation"))

quietly(f) = redirect_stdout(f, devnull)

# ---------------------------------------------------------------------------------------
# helpers to check isolating intervals
# an interval [a, a] means the exact root a; [a, b] with a < b means the open interval (a, b)
# (±1//0 stand for ±infinity)
inint(r, iv) = iv[1] == iv[2] ? r == iv[1] : (min(iv...) < r < max(iv...))
function isolates(intervals, roots)
    length(intervals) == length(roots) || return false
    all(r -> count(iv -> inint(r, iv), intervals) == 1, roots) &&
        all(iv -> count(r -> inint(r, iv), roots) == 1, intervals)
end
# A fresh module with `using Test` and an `include` that resolves relative paths against
# `basedir`, like the file being run as a script from Test/.
function sandbox(name::Symbol, basedir::AbstractString)
    m = Module(name)
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, isabspath(p) ? p : joinpath($basedir, p))))
    Core.eval(m, :(using Test))
    return m
end

# Run a test script statement by statement in a sandbox.
#  * statements whose text matches `skip` are not evaluated (returned count)
#  * `@test` statements starting on a line in `broken_lines` are run as `@test_broken`
#    (verified failures, see the comments at the call site)
function run_script(path; skip = nothing, broken_lines = Int[])
    m = sandbox(Symbol(splitext(basename(path))[1]), dirname(path))
    ast = Meta.parseall(read(path, String); filename = path)
    line = 0
    skipped = 0
    for ex in ast.args
        if ex isa LineNumberNode
            line = ex.line
            continue
        end
        if skip !== nothing && occursin(skip, string(ex))
            skipped += 1
            continue
        end
        if line in broken_lines && Meta.isexpr(ex, :macrocall) && ex.args[1] === Symbol("@test")
            ex = Expr(:macrocall, Symbol("@test_broken"), ex.args[2:end]...)
        end
        Core.eval(m, ex)
    end
    return skipped
end
ratpoly(roots) = Polynomial(Rational{BigInt}.(coeffs(fromroots(roots))))

const RI = alcyon.Algebra.Polynomials.RootIsolation
const PU = RI.PolynomialUtility
const S = RI.SturmModule
const V = RI.VincentModule

@testset "RootIsolation" begin

    @testset "existing tests: Test/DataSetTest.jl" begin
        # benchmark/dataset/DataSet.jl reads ds50C.json from the working directory when it is
        # loaded (a demo println at the end of the file): run it where the data now lives.
        cd(DATADIR) do
            quietly(() -> run_script(joinpath(TESTDIR, "DataSetTest.jl")))
        end
    end

    @testset "existing tests: Test/$f" for f in ("PolynomialWithRootsTest.jl", "RootGeneratorTest.jl")
        run_script(joinpath(TESTDIR, f))
    end

    @testset "existing tests: Test/PolynomialUtilityTest.jl" begin
        # Verified failures with the current Polynomials.jl (API drift), run as @test_broken:
        #  line 70      minusPolynomial(zero polynomial): coeffs() of the zero polynomial is now
        #               empty, so `coefficients[1]` throws a BoundsError.
        #  lines 86-93  divide(): builds `Polynomial(zeros(Rational, deg))`; a Polynomial with
        #               the abstract element type `Rational` can no longer be constructed.
        #  lines 104-128 gcd / squareFreeFactorization / isSquareFree are built on divide().
        broken = vcat(70, 86:93, 104:109, 112:116, 119:128)
        run_script(joinpath(TESTDIR, "PolynomialUtilityTest.jl"); broken_lines = broken)
    end

    @testset "existing tests: Test/IntervalCheckTest.jl (Oscar-free part)" begin
        # Skips `using Oscar` and everything that uses Oscar (getSqrt2 builds sqrt(2) with
        # Oscar's PolynomialRing / QQBar; the checkOscarRoots tests call it).
        # (it includes benchmark/dataset/DataSet.jl, which reads ds50C.json: run it in DATADIR)
        skipped = cd(DATADIR) do
            quietly(() -> run_script(joinpath(TESTDIR, "IntervalCheckTest.jl");
                                     skip = r"\bOscar\b|getSqrt2|QQBar|PolynomialRing"))
        end
        @test skipped == 11     # `using Oscar`, getSqrt2 and its 9 checkOscarRoots tests
        # Oscar not installed: too heavy for the test machine.
        @test_broken Base.find_package("Oscar") !== nothing
    end

    @testset "Sturm sequence" begin
        seq = S.getSturmSequence(Polynomial([1, -7//2, 2, -3]))    # docstring example
        @test length(seq) == 4
        @test seq[1] == Polynomial([1, -7//2, 2, -3])
        @test seq[2] == Polynomial([-7//2, 4, -9])
        @test seq[3] == Polynomial([-20//27, 55//27])
        @test seq[4] == Polynomial([783//242])
        p = ratpoly([1, 2, -3])
        sq = S.getSturmSequence(p)
        # sign changes at -inf / +inf differ by the number of real roots
        @test S.signCount(sq, -1 // 0) - S.signCount(sq, 1 // 0) == 3
        @test S.signCount(sq, 0) - S.signCount(sq, 3) == 2         # roots 1, 2 in (0, 3]
    end

    @testset "Sturm real root isolation" begin
        @test isolates(S.Sturm(ratpoly([1, 2, -3])), [1, 2, -3])
        # Int coefficients work too
        @test isolates(S.Sturm(fromroots([1, 2, -3])), [1, 2, -3])
        @test isolates(S.Sturm(ratpoly([1//2, 3, -7//3, 0])), [1//2, 3, -7//3, 0])
        @test isolates(S.Sturm(ratpoly([-5, -1, 1, 4, 10, 11])), [-5, -1, 1, 4, 10, 11])
        @test isolates(S.Sturm(Polynomial(Rational{BigInt}[-2, 0, 1])), [-sqrt(2), sqrt(2)])
        @test isempty(S.Sturm(Polynomial(Rational{BigInt}[1, 0, 1])))  # x^2+1: no real roots
        # BUG: on a non-square-free polynomial, e.g. (x-1)^2 (x-2), Sturm recurses forever in
        # bisection() and dies with a StackOverflowError (it leaves the process in a corrupted
        # state, so it is not executed here). Sturm should first make the input square-free.
        # (PolynomialUtility.isSquareFree, which Sturm would need, is itself broken: see above)
        @test_broken (try !PU.isSquareFree(Polynomial(Rational{Int}.(coeffs(fromroots([1, 1, 2]))))) catch; false end)
        @test_skip isolates(S.Sturm(ratpoly([1, 1, 2])), [1, 2])
    end

    @testset "Vincent (continued fractions / VAS)" begin
        @test V.getConvergents([1, 2, 3]) == [3//2, 10//7]   # [1;2,3] = 10/7
        @test V.getConvergents([5]) == [1//0, 5//1]
        @test V.getInterval([2, 3], 1) == [2//1, 7//3]
        @test V.getInterval([0, 1], -1) == [-1//1, 0//1]
        @test V.recursiveFraction(1//1, 3//2, 3) == 10//7
        @test V.sortIntervals(Vector{Number}[[3, 1], [0, 2]]) == [[0, 2], [1, 3]]

        @test isolates(V.Vincent(ratpoly([1, 2, -3])), [1, 2, -3])
        @test isolates(V.Vincent(fromroots([1, 2, -3])), [1, 2, -3])
        @test isolates(V.Vincent(ratpoly([-5, -1, 1, 4, 10, 11])), [-5, -1, 1, 4, 10, 11])
        @test isolates(V.Vincent(Polynomial(Rational{BigInt}[-2, 0, 1])), [-sqrt(2), sqrt(2)])
        @test isempty(V.Vincent(Polynomial(Rational{BigInt}[1, 0, 1])))
        # repeated roots are reported once
        @test isolates(V.Vincent(ratpoly([1, 1, 2])), [1, 2])
        # intervals come out sorted
        iv = V.Vincent(ratpoly([-5, -1, 1, 4, 10, 11]))
        @test issorted(iv, lt = (x, y) -> x[1] < y[1])
        # BUG: a root at 0 is lost: Vincent never tests p(0) == 0 (it only checks x = 1 in
        # findIntervals), so for roots {1/2, 3, -7/3, 0} only 3 intervals are returned.
        @test_broken isolates(V.Vincent(ratpoly([1//2, 3, -7//3, 0])), [1//2, 3, -7//3, 0])
        @test length(V.Vincent(ratpoly([1//2, 3, -7//3, 0]))) == 3
        @test isolates(V.Vincent(ratpoly([1//2, 3, -7//3])), [1//2, 3, -7//3])
    end

    @testset "Sturm and Vincent agree on the number of real roots" begin
        for roots in ([1, 2, -3], [-4, -2, 7], [1//3, 2//5, 5], [-9, -8, 0//1 + 1, 6, 12])
            p = ratpoly(roots)
            @test length(S.Sturm(p)) == length(V.Vincent(p)) == length(roots)
        end
    end

    @testset "AlgebraicNumbers" begin
        # BUG: julia/src/AlgebraicNumbers/AlgebraicNumber.jl throws while being loaded:
        # `gr= CF(() -> 1)` (line 115) uses `CF`, which is not defined (and the new
        # ContinuedFraction(f::Function) method has an unbound type parameter T). It is
        # therefore not part of alcyon.Algebra.Polynomials.RootIsolation.
        path = joinpath(@__DIR__, "..", "julia", "src", "AlgebraicNumbers", "AlgebraicNumber.jl")
        @test_broken (try quietly(() -> Base.include(Module(:ANLoad), path)); true catch; false end)
        @test !isdefined(RI, :AlgebraicNumber)
    end
end
