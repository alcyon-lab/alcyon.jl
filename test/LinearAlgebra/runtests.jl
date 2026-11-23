# Tests of alcyon.LinearAlgebra (src/LinearAlgebra), one file per topic, each run in its own
# module. SmithNormalForm has its own suite (SmithNormalForm/runtests.jl).
#   matrices.jl        matrix.jl, symbolic_matrix.jl
#   linear_systems.jl  linear_system.jl
#   piecewise.jl       piecewise.jl (the piecewise structures, the demo script
#                      scripts/LinearAlgebra/piecewise_demo.jl; test/Symbolic/piecewise.jl until 2026)
#   exact_linear_algebra.jl  exact_linear_algebra.jl (conversion to Rational{BigInt}, rank over QQ)
#   polyhedral_omega.jl      Polyhedral Omega, solve(::LinearSystem{ZZ,NN}) (with
#                            polyhedral_omega_prototype.jl and prototype_cases.jl); in
#                            test/Combinatorics from the concept-placement pass to 2026 (git mv)
#   polyhedral_omega_symbolics.jl  the Symbolics.jl output (`output = :symbolics`)
#   polyhedral_omega_parametric.jl  a symbolic right-hand side, solve(::LinearSystem{Symbolic{ZZ},NN},
#                            values), compared with the numeric solve (2026)
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos; the topic files name the authors of
# the tested code.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("matrices.jl", "linear_systems.jl", "piecewise.jl", "exact_linear_algebra.jl", "polyhedral_omega.jl",
          "polyhedral_omega_symbolics.jl", "polyhedral_omega_parametric.jl")
    m = Module(Symbol("LinearAlgebra_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/LinearAlgebra/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
