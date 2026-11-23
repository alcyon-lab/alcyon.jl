# Tests of alcyon.Functions (src/Functions), one file per topic, each run in its own module:
#   piecewise.jl   the piecewise structures (Constraint, CaseCondition, CaseValue, IndexSet, Case),
#                  their constructors and the demo script scripts/Functions/piecewise_demo.jl
#                  (test/Symbolic/piecewise.jl until 2026, then briefly test/LinearAlgebra/)
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos; the topic files name the authors of
# the tested code.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

@testset "alcyon.Functions: the module" begin
    @test alcyon.Functions isa Module
    @test issubset([:Constraint, :CaseCondition, :CaseValue, :IndexSet, :Case], names(alcyon.Functions))
    # the cases of alcyon.LinearAlgebra's SymbolicMatrix are these
    @test fieldtype(alcyon.LinearAlgebra.SymbolicMatrix, :cases) == Array{alcyon.Functions.Case}
end

for f in ("piecewise.jl",)
    m = Module(Symbol("Functions_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/Functions/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
