# Tests of packages/Algebra (alcyon.Algebra) that are not in test/core/algebra.jl (the
# structures) or in the nested modules' own tests (Polynomials/test, RootIsolation/test):
#   rational_functions.jl   RationalGeneratingFunction (consolidation step 4)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("rational_functions.jl",)
    m = Module(Symbol("Algebra_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "Algebra/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
