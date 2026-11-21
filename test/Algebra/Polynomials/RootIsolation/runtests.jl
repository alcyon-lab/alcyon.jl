# Tests for alcyon.Algebra.Polynomials.RootIsolation (src/Algebra/Polynomials/RootIsolation).
# Authors of the tested code: h sabri (RootIsolation: Sturm, Vincent, PolynomialUtility, the
# dataset generators), the SLV port (original Maple author not recorded), Zafeirakis
# Zafeirakopoulos (Milne, Maple original).
#
# Run with the whole alcyon test suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#
# This file was the test file of the former subpackage alcyon.Algebra.Polynomials.RootIsolation
# (h sabri's code; moved with git mv). Consolidation step 2 (2026) merged into it the tests of
# the former RootIsolationBranch (the same code: Sturm, Vincent and PolynomialUtility were
# byte-identical, the dataset generators of the branch differ and are tested too) and includes
# the tests of the SLV and Milne ports (slv.jl, milne.jl) and the agreement of the methods
# (agreement.jl).
# 1. Runs h sabri's own test scripts upstream/*.jl (next to this file), each in its own sandbox
#    module (they include the dataset generators directly), against the generators in
#    data/rootisolation/generators/ and against the RootIsolation branch versions in
#    data/alcyon-lab-RootIsolation/generators/. upstream/IntervalCheckTest.jl needs Oscar, which is NOT installed (too heavy for the test machine): its Oscar-free tests
#    are run, the Oscar ones are recorded as @test_broken.
# 2. polynomial_utility.jl (next to this file; the former Test/PolynomialUtilityTest.jl; the @test that the
#    former runner turned into @test_broken by line number now pass, see that file).
# 3. Sturm / Vincent real root isolation on polynomials with known roots.
# The benchmark scripts (benchmarks/Algebra/Polynomials/RootIsolation/), the dataset generators'
# main programs and scripts/Algebra/Polynomials/RootIsolation/ (graph/, mpsolve/) need Oscar, MPSolve, Plots, ... and are not run.

using Test
using Polynomials
using alcyon

const TESTDIR = normpath(joinpath(@__DIR__, "upstream"))

quietly(f) = redirect_stdout(f, devnull)

# include a test file of this folder in a fresh module (they define the same globals)
function include_fresh(file)
    m = Module(Symbol(splitext(file)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, isabspath(p) ? p : joinpath($(@__DIR__), p))))
    Base.include(m, joinpath(@__DIR__, file))
    return nothing
end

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
# `basedir` (like the file being run as a script from upstream/), after `pathmap`.
function sandbox(name::Symbol, basedir::AbstractString, pathmap)
    m = Module(name)
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, $pathmap(isabspath(p) ? p : normpath(joinpath($basedir, p))))))
    Core.eval(m, :(using Test))
    return m
end

# Run a test script statement by statement in a sandbox; statements whose text matches `skip`
# are not evaluated (returns their number). `pathmap` maps the included files (to run the
# scripts against the RootIsolation-branch versions of the dataset generators).
function run_script(path; skip = nothing, pathmap = identity)
    m = sandbox(Symbol(splitext(basename(path))[1]), dirname(path), pathmap)
    ast = Meta.parseall(read(path, String); filename = path)
    skipped = 0
    for ex in ast.args
        ex isa LineNumberNode && continue
        if skip !== nothing && occursin(skip, string(ex))
            skipped += 1
            continue
        end
        Core.eval(m, ex)
    end
    return skipped
end
# the dataset generators: data/rootisolation/generators/ (h sabri) and the RootIsolation branch
# versions, data/alcyon-lab-RootIsolation/generators/ (next to the data they produce, since the
# layout restructure of 2026; data_generators/ and data_generators/branch/ before)
const GENERATORS = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "data", "rootisolation", "generators"))
const BRANCH_GENERATORS = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "data", "alcyon-lab-RootIsolation", "generators"))
to_branch(p) = startswith(p, GENERATORS * "/") ? joinpath(BRANCH_GENERATORS, relpath(p, GENERATORS)) : p
ratpoly(roots) = Polynomial(Rational{BigInt}.(coeffs(fromroots(roots))))

const RI = alcyon.Algebra.Polynomials.RootIsolation
const PU = RI.PolynomialUtility
const S = RI.SturmModule
const V = RI.VincentModule

@testset "RootIsolation" begin

    @testset "h sabri's tests: upstream/$f ($(name))" for f in ("DataSetTest.jl", "PolynomialWithRootsTest.jl",
                                                                      "RootGeneratorTest.jl"),
                                                                (name, pm) in (("data/rootisolation/generators", identity),
                                                                               ("data/alcyon-lab-RootIsolation/generators", to_branch))
        # the generators' DataSet.jl reads ds50C.json (now from data/rootisolation) when it is
        # loaded, and prints it
        quietly(() -> run_script(joinpath(TESTDIR, f); pathmap = pm))
    end

    @testset "h sabri's tests: upstream/IntervalCheckTest.jl (Oscar-free part)" begin
        # Skips `using Oscar` and everything that uses Oscar (getSqrt2 builds sqrt(2) with
        # Oscar's PolynomialRing / QQBar; the checkOscarRoots tests call it).
        skipped = quietly(() -> run_script(joinpath(TESTDIR, "IntervalCheckTest.jl");
                                           skip = r"\bOscar\b|getSqrt2|QQBar|PolynomialRing"))
        @test skipped == 11     # `using Oscar`, getSqrt2 and its 9 checkOscarRoots tests
        # Oscar not installed: too heavy for the test machine.
        @test_broken Base.find_package("Oscar") !== nothing
    end

    @testset "h sabri's tests: polynomial_utility.jl" begin
        include_fresh("polynomial_utility.jl")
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
        # consolidation step 2: the same on alcyon's polynomial type
        u = alcyon.Algebra.Polynomials.UnivariatePolynomial(p)
        sq = S.getSturmSequence(u)
        @test sq[2] == alcyon.Algebra.Polynomials.derivative(u)
        @test S.signCount(sq, -1 // 0) - S.signCount(sq, 1 // 0) == 3
        @test RI.count_real_roots(u) == 3 && RI.count_real_roots(u, 0, 3) == 2
    end

    @testset "Sturm real root isolation" begin
        @test isolates(S.Sturm(ratpoly([1, 2, -3])), [1, 2, -3])
        # Int coefficients work too
        @test isolates(S.Sturm(fromroots([1, 2, -3])), [1, 2, -3])
        @test isolates(S.Sturm(ratpoly([1//2, 3, -7//3, 0])), [1//2, 3, -7//3, 0])
        @test isolates(S.Sturm(ratpoly([-5, -1, 1, 4, 10, 11])), [-5, -1, 1, 4, 10, 11])
        @test isolates(S.Sturm(Polynomial(Rational{BigInt}[-2, 0, 1])), [-sqrt(2), sqrt(2)])
        @test isempty(S.Sturm(Polynomial(Rational{BigInt}[1, 0, 1])))  # x^2+1: no real roots
        # fixed in consolidation step 2: on a non-square-free polynomial, e.g. (x-1)^2 (x-2),
        # Sturm recursed forever in bisection() (StackOverflowError); it now uses the
        # square-free part. (PolynomialUtility.isSquareFree, then broken too, works.)
        @test (try !PU.isSquareFree(Polynomial(Rational{Int}.(coeffs(fromroots([1, 1, 2]))))) catch; false end)
        @test isolates(S.Sturm(ratpoly([1, 1, 2])), [1, 2])
        # fixed in consolidation step 2: a root at 0 that is the only root in (-inf, 0] was
        # returned as the interval [-inf, 0], with the root on its boundary
        @test isolates(S.Sturm(ratpoly([0, 1])), [0, 1])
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
        # fixed in consolidation step 2: a root at 0 was lost (Vincent only tested x = 1 in
        # findIntervals), so for roots {1/2, 3, -7/3, 0} only 3 intervals were returned.
        @test isolates(V.Vincent(ratpoly([1//2, 3, -7//3, 0])), [1//2, 3, -7//3, 0])
        # (formerly pinned: @test length(V.Vincent(ratpoly([1//2, 3, -7//3, 0]))) == 3)
        @test length(V.Vincent(ratpoly([1//2, 3, -7//3, 0]))) == 4
        @test isolates(V.Vincent(ratpoly([1//2, 3, -7//3])), [1//2, 3, -7//3])
    end

    @testset "Sturm and Vincent agree on the number of real roots" begin
        for roots in ([1, 2, -3], [-4, -2, 7], [1//3, 2//5, 5], [-9, -8, 0//1 + 1, 6, 12])
            p = ratpoly(roots)
            @test length(S.Sturm(p)) == length(V.Vincent(p)) == length(roots)
        end
    end

    @testset "SLV port (test/slv.jl)" begin
        include_fresh("slv.jl")
    end
    @testset "Milne port (test/milne.jl)" begin
        include_fresh("milne.jl")
    end
    @testset "Descartes, Sturm and Vincent agree (test/agreement.jl)" begin
        include_fresh("agreement.jl")
    end
end
