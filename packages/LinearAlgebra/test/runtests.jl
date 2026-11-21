# Tests of alcyon.LinearAlgebra (packages/LinearAlgebra), one file per topic, each run in its own
# module. SmithNormalForm has its own suite (SmithNormalForm/test/runtests.jl). Polyhedral Omega,
# tested here until the concept-placement pass (2026), is in alcyon.Combinatorics
# (packages/Combinatorics/test/polyhedral_omega.jl).
#   matrices.jl        matrix.jl, symbolic_matrix.jl
#   linear_systems.jl  linear_system.jl
#   exact_linear_algebra.jl  exact_linear_algebra.jl (conversion to Rational{BigInt}, rank over QQ)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("matrices.jl", "linear_systems.jl", "exact_linear_algebra.jl")
    m = Module(Symbol("LinearAlgebra_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "LinearAlgebra/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
