# Tests for the standalone symbolic-index-set files merged from the `gizem` branch:
#   src/Init.jl, src/Structures.jl, src/Types.jl, src/Util.jl (and the demo script src/Test.jl)
# Original author: gizemsungu
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/gizem.jl
#
# These files are not part of the `alcyon` module; they are included here into a sandbox
# module so that their definitions do not leak into Main.

using Test

const GIZEM_SRC = normpath(joinpath(@__DIR__, "..", "src"))

module GizemSandbox
    # Init.jl itself includes Structures.jl, Types.jl and Util.jl (paths relative to src/)
    include(joinpath(Main.GIZEM_SRC, "Init.jl"))
end

module GizemDemoSandbox
    # src/Test.jl is the authors' demo script (it defines a module literally called `Test`)
end

const GI = GizemSandbox.Init
const GS = GI.Structures
const GT = GI.Types
const GU = GI.Util

# Some functions print while they work (Types.getIndices); keep test output clean.
quietly(f) = redirect_stdout(f, devnull)

@testset "gizem branch: Init/Structures/Types/Util" begin

    @testset "modules load" begin
        @test GI isa Module
        @test GS isa Module
        @test GT isa Module
        @test GU isa Module
        for T in (:Constraint, :Condition, :IndexSet, :Value, :Case, :SymbolicMatrix)
            @test isdefined(GS, T)
        end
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
        # BUG: getOperations(symbols::Array{Symbol}) refers to an undefined variable `arg`
        # (the loop variable is `symbol`), so it throws UndefVarError for any non-empty input.
        @test_broken (try GT.getOperations([:+, :i]) == [:+] catch; false end)
        # the empty input never reaches the buggy line
        @test GT.getOperations(Symbol[]) == Symbol[]
    end

    @testset "Types.getExpressions" begin
        @test GT.getExpressions(:(i + j == 10)) == [:(i + j)]
        @test GT.getExpressions(:((i + 1) * (j - 2))) == [:(i + 1), :(j - 2)]
        @test GT.getExpressions(:(f(g(h(x))))) == [:(h(x))]
        # BUG (inconsistency): the 2-argument helper collects leaf expressions (expressions with
        # no sub-expressions), but the 1-argument entry point never considers the top-level
        # expression itself, so a leaf expression yields an empty list instead of [expr].
        @test_broken GT.getExpressions(:(i + 1)) == [:(i + 1)]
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
        @test cond.system == [:(i >= 4), :(j <= 6)]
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
        @test v isa GS.Value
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
        M = GS.SymbolicMatrix([case], 3, 3)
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
        # BUG: the array-of-elements method pushes the undefined variable `element`
        # instead of the loop variable `e`, so adding any new element throws UndefVarError.
        @test_broken (try GU.putUniqElement(Any[1], Any[1, 2]) == Any[1, 2] catch; false end)
        @test_throws UndefVarError GU.putUniqElement(Any[1], Any[1, 2])
    end

    @testset "demo script src/Test.jl runs" begin
        ok = quietly() do
            try
                Core.eval(GizemDemoSandbox, :(include($(joinpath(GIZEM_SRC, "Test.jl")))))
                true
            catch e
                @error "src/Test.jl failed" exception = e
                false
            end
        end
        @test ok
        demo = GizemDemoSandbox.Test
        @test demo.condition1 isa demo.Init.Structures.Condition
        @test demo.indexSet1.dimension == 2
        @test demo.value.free_variables == [:i, :j]
    end
end
