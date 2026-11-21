# Tests of alcyon.LinearAlgebra (src/LinearAlgebra), one file per topic, each run in its own
# module. SmithNormalForm has its own suite (SmithNormalForm/runtests.jl). Polyhedral Omega,
# tested here until the concept-placement pass (2026), is in alcyon.Combinatorics
# (test/Combinatorics/polyhedral_omega.jl).
#   matrices.jl        matrix.jl, symbolic_matrix.jl
#   linear_systems.jl  linear_system.jl
#   exact_linear_algebra.jl  exact_linear_algebra.jl (conversion to Rational{BigInt}, rank over QQ)
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos; the topic files name the authors of
# the tested code.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("matrices.jl", "linear_systems.jl", "exact_linear_algebra.jl")
    m = Module(Symbol("LinearAlgebra_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/LinearAlgebra/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
