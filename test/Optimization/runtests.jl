# Tests of alcyon.Optimization (src/Optimization), one file per topic, each run in its own
# module:
#   integer_optimization.jl   solve(::LinearSystem{ZZ,NN}, f, values): Polyhedral Omega with an
#                             objective row (2026: from test/Combinatorics/polyhedral_omega.jl and
#                             polyhedral_omega_symbolics.jl)
#   integer_optimization_parametric.jl  solve(::LinearSystem{Symbolic{ZZ},NN}, f, values): with a
#                             symbolic right-hand side (2026)
# Authors of the tested code: Zafeirakis Zafeirakopoulos (alcyon; first in Sena Erdoğan's
# commit c74b82c), İsmail Tapan (the integer optimization, from his Polyhedral Omega
# implementation); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
using Test
using alcyon

for f in ("integer_optimization.jl", "integer_optimization_parametric.jl")
    m = Module(Symbol("Optimization_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/Optimization/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end

@testset "Optimization (module)" begin
    O = alcyon.Optimization
    @test O isa Module
    # the module exports `solve` (alcyon.LinearAlgebra.solve, with its integer-optimization
    # method) and defines no types
    @test names(O) == [:Optimization, :solve]
    @test !any(n -> !startswith(string(n), "#") && getfield(O, n) isa DataType &&
                    parentmodule(getfield(O, n)) === O, names(O; all = true))
    @test occursin("Integer optimization", string(Base.Docs.doc(Base.Docs.Binding(alcyon, :Optimization))))
end
