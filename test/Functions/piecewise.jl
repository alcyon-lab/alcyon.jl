# Tests for the piecewise structures of alcyon.Functions (src/Functions/piecewise.jl; in
# alcyon.Symbolic, src/Symbolic/piecewise.jl, until 2026, when that module was dissolved, then
# briefly in alcyon.LinearAlgebra):
# Constraint, CaseCondition, CaseValue, IndexSet, Case, their constructors createConstraint,
# createCondition, createIndexSet, createCaseValue (alias createValue), and putUniqElement; and the demo
# scripts/Functions/piecewise_demo.jl.
# Authors of the tested code: Zafeirakis Zafeirakopoulos (alcyon.jl; the piecewise structures,
# formerly alcyon.Symbolics, src/Symbolics.jl and src/Symbolics/Piecewise.jl, first in Sena
# Erdoğan's commit c74b82c, see CREDITS.md); Gizem Sungu (gizemsungu), `gizem` branch of
# alcyon-lab/alcyon.jl, 2021 (src/Init.jl, src/Structures.jl, src/Util.jl and the demo
# src/Test.jl). Tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos: this file was
# test/core/symbolics.jl until the concept-placement pass, 2026, and the tests of the gizem code
# were in packages/Symbolic/test/gizem.jl.
#
# Run by test/Functions/runtests.jl (until 2026 included by test/Symbolic/runtests.jl).
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

const S = alcyon.Functions
quietly(f) = redirect_stdout(f, devnull)

const SCRIPTS_DIR = normpath(joinpath(@__DIR__, "..", "..", "scripts", "Functions"))

module PiecewiseDemoSandbox
    # scripts/Functions/piecewise_demo.jl is Gizem Sungu's demo script (module SymbolicDemo)
end

@testset "piecewise structures" begin
    @testset "Constraint, CaseCondition, IndexSet, CaseValue, Case" begin
        c = S.Constraint(:(i >= 1), [:i])
        @test c.expr == :(i >= 1) && c.symbols == [:i]
        cc = S.CaseCondition([c, S.Constraint(:(j <= i), [:i, :j])], [:i, :j])
        @test length(cc.system) == 2
        is = S.IndexSet([cc], 2)
        @test is.dimension === Int16(2)
        v = S.CaseValue(:(i + j), [:i, :j], Symbol[])
        case = S.Case(v, is)
        @test case.value === v && case.indices === is
        # mutable
        case.indices.dimension = 3
        @test is.dimension == 3
        @test_throws MethodError S.Constraint(:i, [:i])        # expr must be an Expr
        # simplify is a stub that returns its argument unchanged
        @test S.simplify(is) === is
    end

    @testset "types and the alias Condition" begin
        @test S isa Module
        # gizem's Structures.Value is now CaseValue (Value is the symbolic scalar of Polyhedral Omega), and
        # Structures.SymbolicMatrix is merged into alcyon.LinearAlgebra.SymbolicMatrix
        for T in (:Constraint, :Condition, :IndexSet, :CaseValue, :Case)
            @test isdefined(S, T)
        end
        @test S.Condition === S.CaseCondition
    end

    @testset "createConstraint" begin
        c = S.createConstraint(:(i >= 4))
        @test c isa S.Constraint
        @test c.expr == :(i >= 4)
        @test c.symbols == [:>=, :i]
    end

    @testset "createCondition" begin
        c1 = S.createConstraint(:(i >= 4))
        c2 = S.createConstraint(:(j <= 6))
        c3 = S.createConstraint(:(i == j))
        cond = S.createCondition(c1, c2)
        @test cond isa S.Condition
        # CONFLICT resolved in consolidation step 1: gizem's Condition held the expressions,
        # the merged CaseCondition holds the Constraints themselves
        @test cond.system == [c1, c2]
        @test S.expressions(cond) == [:(i >= 4), :(j <= 6)]
        @test S.CaseCondition([:(i >= 4), :(j <= 6)], [:i, :j]).system[2].expr == :(j <= 6)
        @test cond.symbols == [:>=, :i, :<=, :j]
        # symbols are made unique
        cond2 = S.createCondition(c1, c2, c3)
        @test length(cond2.system) == 3
        @test cond2.symbols == [:>=, :i, :<=, :j, :(==)]
        @test allunique(cond2.symbols)
        # no constraints
        cond0 = S.createCondition()
        @test isempty(cond0.system) && isempty(cond0.symbols)
    end

    @testset "createIndexSet" begin
        c1 = S.createConstraint(:(i >= 4))
        c2 = S.createConstraint(:(j <= 6))
        c3 = S.createConstraint(:(k == 1))
        condA = S.createCondition(c1, c2)
        condB = S.createCondition(c3, c1)
        is1 = S.createIndexSet(condA)
        @test is1 isa S.IndexSet
        @test is1.dimension == 2
        @test length(is1.conditions) == 1
        @test is1.conditions[1] === condA
        is2 = S.createIndexSet(condA, condB)
        @test is2.dimension == 3          # i, j, k counted once each
        @test length(is2.conditions) == 2
        @test is2.dimension isa Int16
    end

    @testset "createCaseValue" begin
        v = quietly(() -> S.createCaseValue(:(i + j == 10), [:m, :n]))
        @test v isa S.CaseValue      # gizem's Structures.Value
        @test v.expr == :(i + j == 10)
        @test v.free_variables == [:i, :j]
        @test v.bound_constants == [:m, :n]
        # gizem's name createValue is a deprecated alias (concept-placement pass)
        @test S.createValue === S.createCaseValue
        w = S.createValue(:(i + j == 10), [:m, :n])
        @test w isa S.CaseValue && w.expr == v.expr && w.free_variables == v.free_variables
    end

    @testset "Case" begin
        cond = S.createCondition(S.createConstraint(:(i == j)))
        is = S.createIndexSet(cond)
        v = quietly(() -> S.createCaseValue(:(i + j), Symbol[]))
        case = S.Case(v, is)
        @test case.value === v
        @test case.indices === is
        # (the SymbolicMatrix of this case is tested in test/LinearAlgebra/matrices.jl)
    end

    @testset "putUniqElement" begin
        a = Any[1, 2]
        @test S.putUniqElement(a, 3) == Any[1, 2, 3]
        @test S.putUniqElement(a, 3) == Any[1, 2, 3]     # not inserted twice
        @test S.putUniqElement(Any[], :x) == Any[:x]
        # only Array{Any} is accepted
        @test_throws MethodError S.putUniqElement([1, 2], 3)
        # array-of-elements method: when every element is already present nothing is pushed
        @test S.putUniqElement(Any[1, 2], Any[1, 2]) == Any[1, 2]
        # The array-of-elements method pushed the undefined variable `element` instead of the
        # loop variable `e`, so adding any new element threw UndefVarError (the @test_throws
        # UndefVarError that pinned this was replaced by the correct behaviour).
        @test (try S.putUniqElement(Any[1], Any[1, 2]) == Any[1, 2] catch; false end)   # fixed in consolidation step 1
        @test S.putUniqElement(Any[1], Any[2, 1, 3]) == Any[1, 2, 3]
    end

    @testset "demo script (scripts/Functions/piecewise_demo.jl) runs" begin
        ok = quietly() do
            try
                Core.eval(PiecewiseDemoSandbox, :(include($(joinpath(SCRIPTS_DIR, "piecewise_demo.jl")))))
                true
            catch e
                @error "piecewise_demo.jl failed" exception = e
                false
            end
        end
        @test ok
        demo = PiecewiseDemoSandbox.SymbolicDemo
        @test demo.condition1 isa alcyon.Functions.CaseCondition
        @test demo.indexSet1.dimension == 2
        @test demo.value.free_variables == [:i, :j]
    end
end
