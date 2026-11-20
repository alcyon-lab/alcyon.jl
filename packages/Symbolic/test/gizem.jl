# Tests for the symbolic-index-set code merged from the `gizem` branch (Gizem Sungu,
# gizemsungu): src/Init.jl, src/Structures.jl, src/Types.jl, src/Util.jl and the demo script
# src/Test.jl.
#
# Consolidation step 1: that code is now part of alcyon.Symbolic (packages/Symbolic/
# Expressions.jl, Piecewise.jl, Util.jl; demo packages/Symbolic/examples/gizem_demo.jl), so these
# tests run against alcyon.Symbolic instead of a sandbox copy of the standalone files. The old
# module names GI (Init), GS (Structures), GT (Types), GU (Util) all point to alcyon.Symbolic.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

const SYMBOLIC_DIR = normpath(joinpath(@__DIR__, ".."))

module GizemDemoSandbox
    # packages/Symbolic/examples/gizem_demo.jl is the author's demo script (module SymbolicDemo)
end

const GI = alcyon.Symbolic
const GS = alcyon.Symbolic
const GT = alcyon.Symbolic
const GU = alcyon.Symbolic

# Some functions print while they work (Types.getIndices); keep test output clean.
quietly(f) = redirect_stdout(f, devnull)

@testset "gizem branch: Init/Structures/Types/Util" begin

    @testset "modules load" begin
        @test GI isa Module
        # gizem's Structures.Value is now CaseValue (Value is POGA's symbolic scalar), and
        # Structures.SymbolicMatrix is merged into alcyon.LinearAlgebra.SymbolicMatrix
        for T in (:Constraint, :Condition, :IndexSet, :CaseValue, :Case)
            @test isdefined(GS, T)
        end
        @test GS.Condition === GS.CaseCondition
        @test isdefined(alcyon.LinearAlgebra, :SymbolicMatrix)
    end

    @testset "Types.isIndex / isOperation" begin
        @test GT.isIndex(:i)
        @test GT.isIndex(:j)
        @test GT.isIndex(:abc)
        @test !GT.isIndex(:I)          # upper case is not an index
        @test !GT.isIndex(:i1)         # digits are not allowed
        @test !GT.isIndex(:>=)
        @test !GT.isIndex(:+)
        for op in (:+, :-, :>=, :<=, :(==), :*, :&, :%)
            @test GT.isOperation(op)
        end
        @test !GT.isOperation(:i)
        @test !GT.isOperation(:/)
    end

    @testset "Types.getSymbols" begin
        @test GT.getSymbols(:(i >= 4)) == [:>=, :i]
        @test GT.getSymbols(:(i + j == 10)) == [:(==), :+, :i, :j]
        @test GT.getSymbols(:(2 * k)) == [:*, :k]
        acc = Symbol[:z]
        @test GT.getSymbols(:(a - b), acc) === acc
        @test acc == [:z, :-, :a, :b]
    end

    @testset "Types.getIndices" begin
        @test quietly(() -> GT.getIndices(:(i >= 4))) == [:i]
        @test quietly(() -> GT.getIndices(:(i + j == 10))) == [:i, :j]
        @test quietly(() -> GT.getIndices(:(I + 1 == 3))) == Symbol[]
        @test GT.getIndices([:i, :>=, :J, :k]) == [:i, :k]
        acc = Symbol[:m]
        @test GT.getIndices(:(n + 1), acc) == [:m, :n]
    end

    @testset "Types.getOperations" begin
        @test GT.getOperations(:(i + j == 10)) == [:(==), :+]
        @test GT.getOperations(:(i >= 4)) == [:>=]
        @test GT.getOperations(:(f(i))) == Symbol[]
        # getOperations(symbols::Array{Symbol}) referred to an undefined variable `arg`
        # (the loop variable is `symbol`), so it threw UndefVarError for any non-empty input.
        @test (try GT.getOperations([:+, :i]) == [:+] catch; false end)   # fixed in consolidation step 1
        # the empty input never reaches the buggy line
        @test GT.getOperations(Symbol[]) == Symbol[]
    end

    @testset "Types.getExpressions" begin
        @test GT.getExpressions(:(i + j == 10)) == [:(i + j)]
        @test GT.getExpressions(:((i + 1) * (j - 2))) == [:(i + 1), :(j - 2)]
        @test GT.getExpressions(:(f(g(h(x))))) == [:(h(x))]
        # The 2-argument helper collects leaf expressions (expressions with no sub-expressions),
        # but the 1-argument entry point never considered the top-level expression itself, so a
        # leaf expression yielded an empty list instead of [expr].
        @test GT.getExpressions(:(i + 1)) == [:(i + 1)]   # fixed in consolidation step 1
    end

    @testset "Init.createConstraint" begin
        c = GI.createConstraint(:(i >= 4))
        @test c isa GS.Constraint
        @test c.expr == :(i >= 4)
        @test c.symbols == [:>=, :i]
    end

    @testset "Init.createCondition" begin
        c1 = GI.createConstraint(:(i >= 4))
        c2 = GI.createConstraint(:(j <= 6))
        c3 = GI.createConstraint(:(i == j))
        cond = GI.createCondition(c1, c2)
        @test cond isa GS.Condition
        # CONFLICT resolved in consolidation step 1: gizem's Condition held the expressions,
        # the merged CaseCondition holds the Constraints themselves
        @test cond.system == [c1, c2]
        @test GS.expressions(cond) == [:(i >= 4), :(j <= 6)]
        @test GS.CaseCondition([:(i >= 4), :(j <= 6)], [:i, :j]).system[2].expr == :(j <= 6)
        @test cond.symbols == [:>=, :i, :<=, :j]
        # symbols are made unique
        cond2 = GI.createCondition(c1, c2, c3)
        @test length(cond2.system) == 3
        @test cond2.symbols == [:>=, :i, :<=, :j, :(==)]
        @test allunique(cond2.symbols)
        # no constraints
        cond0 = GI.createCondition()
        @test isempty(cond0.system) && isempty(cond0.symbols)
    end

    @testset "Init.createIndexSet" begin
        c1 = GI.createConstraint(:(i >= 4))
        c2 = GI.createConstraint(:(j <= 6))
        c3 = GI.createConstraint(:(k == 1))
        condA = GI.createCondition(c1, c2)
        condB = GI.createCondition(c3, c1)
        is1 = GI.createIndexSet(condA)
        @test is1 isa GS.IndexSet
        @test is1.dimension == 2
        @test length(is1.conditions) == 1
        @test is1.conditions[1] === condA
        is2 = GI.createIndexSet(condA, condB)
        @test is2.dimension == 3          # i, j, k counted once each
        @test length(is2.conditions) == 2
        @test is2.dimension isa Int16
    end

    @testset "Init.createValue" begin
        v = quietly(() -> GI.createValue(:(i + j == 10), [:m, :n]))
        @test v isa GS.CaseValue      # gizem's Structures.Value
        @test v.expr == :(i + j == 10)
        @test v.free_variables == [:i, :j]
        @test v.bound_constants == [:m, :n]
    end

    @testset "Structures: Case and SymbolicMatrix" begin
        cond = GI.createCondition(GI.createConstraint(:(i == j)))
        is = GI.createIndexSet(cond)
        v = quietly(() -> GI.createValue(:(i + j), Symbol[]))
        case = GS.Case(v, is)
        @test case.value === v
        @test case.indices === is
        M = alcyon.LinearAlgebra.SymbolicMatrix([case], 3, 3)   # gizem's Structures.SymbolicMatrix
        @test M.m == 3 && M.n == 3
        @test length(M.cases) == 1
        # mutable structs
        M.m = 4
        @test M.m == 4
    end

    @testset "Util.putUniqElement" begin
        a = Any[1, 2]
        @test GU.putUniqElement(a, 3) == Any[1, 2, 3]
        @test GU.putUniqElement(a, 3) == Any[1, 2, 3]     # not inserted twice
        @test GU.putUniqElement(Any[], :x) == Any[:x]
        # only Array{Any} is accepted
        @test_throws MethodError GU.putUniqElement([1, 2], 3)
        # array-of-elements method: when every element is already present nothing is pushed
        @test GU.putUniqElement(Any[1, 2], Any[1, 2]) == Any[1, 2]
        # The array-of-elements method pushed the undefined variable `element` instead of the
        # loop variable `e`, so adding any new element threw UndefVarError (the @test_throws
        # UndefVarError that pinned this was replaced by the correct behaviour).
        @test (try GU.putUniqElement(Any[1], Any[1, 2]) == Any[1, 2] catch; false end)   # fixed in consolidation step 1
        @test GU.putUniqElement(Any[1], Any[2, 1, 3]) == Any[1, 2, 3]
    end

    @testset "demo script (packages/Symbolic/examples/gizem_demo.jl) runs" begin
        ok = quietly() do
            try
                Core.eval(GizemDemoSandbox, :(include($(joinpath(SYMBOLIC_DIR, "examples", "gizem_demo.jl")))))
                true
            catch e
                @error "gizem_demo.jl failed" exception = e
                false
            end
        end
        @test ok
        demo = GizemDemoSandbox.SymbolicDemo
        @test demo.condition1 isa alcyon.Symbolic.CaseCondition
        @test demo.indexSet1.dimension == 2
        @test demo.value.free_variables == [:i, :j]
    end
end
