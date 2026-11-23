# Tests for the expression utilities of alcyon.Arithmetic (src/Arithmetic/expressions.jl; in
# alcyon.Symbolic, src/Symbolic/expressions.jl, until 2026, when that module was dissolved):
# isIndex, isOperation, getSymbols, getIndices, getOperations, getExpressions.
# Authors of the tested code: Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl,
# 2021 (src/Types.jl); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos. Consolidation step 1: that code is part of alcyon.Symbolic, so these tests run
# against alcyon.Symbolic instead of a sandbox copy of the standalone files. Was
# packages/Symbolic/test/gizem.jl (with the tests now in piecewise.jl) until the
# concept-placement pass (2026).
#
# Run by test/Arithmetic/runtests.jl (until 2026 included by test/Symbolic/runtests.jl).
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

const S = alcyon.Arithmetic
# Some functions print while they work (gizem's getIndices); keep test output clean.
quietly(f) = redirect_stdout(f, devnull)

@testset "expression utilities" begin

    @testset "isIndex / isOperation" begin
        @test S.isIndex(:i)
        @test S.isIndex(:j)
        @test S.isIndex(:abc)
        @test !S.isIndex(:I)          # upper case is not an index
        @test !S.isIndex(:i1)         # digits are not allowed
        @test !S.isIndex(:>=)
        @test !S.isIndex(:+)
        for op in (:+, :-, :>=, :<=, :(==), :*, :&, :%)
            @test S.isOperation(op)
        end
        @test !S.isOperation(:i)
        @test !S.isOperation(:/)
    end

    @testset "getSymbols" begin
        @test S.getSymbols(:(i >= 4)) == [:>=, :i]
        @test S.getSymbols(:(i + j == 10)) == [:(==), :+, :i, :j]
        @test S.getSymbols(:(2 * k)) == [:*, :k]
        acc = Symbol[:z]
        @test S.getSymbols(:(a - b), acc) === acc
        @test acc == [:z, :-, :a, :b]
    end

    @testset "getIndices" begin
        @test quietly(() -> S.getIndices(:(i >= 4))) == [:i]
        @test quietly(() -> S.getIndices(:(i + j == 10))) == [:i, :j]
        @test quietly(() -> S.getIndices(:(I + 1 == 3))) == Symbol[]
        @test S.getIndices([:i, :>=, :J, :k]) == [:i, :k]
        acc = Symbol[:m]
        @test S.getIndices(:(n + 1), acc) == [:m, :n]
    end

    @testset "getOperations" begin
        @test S.getOperations(:(i + j == 10)) == [:(==), :+]
        @test S.getOperations(:(i >= 4)) == [:>=]
        @test S.getOperations(:(f(i))) == Symbol[]
        # getOperations(symbols::Array{Symbol}) referred to an undefined variable `arg`
        # (the loop variable is `symbol`), so it threw UndefVarError for any non-empty input.
        @test (try S.getOperations([:+, :i]) == [:+] catch; false end)   # fixed in consolidation step 1
        # the empty input never reaches the buggy line
        @test S.getOperations(Symbol[]) == Symbol[]
    end

    @testset "getExpressions" begin
        @test S.getExpressions(:(i + j == 10)) == [:(i + j)]
        @test S.getExpressions(:((i + 1) * (j - 2))) == [:(i + 1), :(j - 2)]
        @test S.getExpressions(:(f(g(h(x))))) == [:(h(x))]
        # The 2-argument helper collects leaf expressions (expressions with no sub-expressions),
        # but the 1-argument entry point never considered the top-level expression itself, so a
        # leaf expression yielded an empty list instead of [expr].
        @test S.getExpressions(:(i + 1)) == [:(i + 1)]   # fixed in consolidation step 1
    end
end
