# Tests for alcyon.Symbolics (src/Symbolics.jl, src/Symbolics/Piecewise.jl).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/symbolics.jl

using Test
using alcyon

@testset "alcyon.Symbolics (piecewise structures)" begin
    S = alcyon.Symbolics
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
