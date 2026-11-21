# Tests of src/Algebra (alcyon.Algebra), one file per topic, each run in its own module;
# the nested modules have their own tests (Polynomials/runtests.jl, Polynomials/RootIsolation/runtests.jl):
#   structures.jl           algebraic structures, number symbols (structures.jl, symbols.jl)
#   backends.jl             the Nemo wrappers (backends.jl)
#   rational_functions.jl   RationalGeneratingFunction (consolidation step 4)
# (structures.jl and backends.jl were the root test/core/algebra.jl until the concept-placement
# pass, 2026)
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos; the topic files name the authors of
# the tested code.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("structures.jl", "backends.jl", "rational_functions.jl")
    m = Module(Symbol("Algebra_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/Algebra/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
