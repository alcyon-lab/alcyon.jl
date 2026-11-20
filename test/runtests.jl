# Test entry point of the root package `alcyon`.
#   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# Components that need other environments have their own suites:
#   test/jl.sh --project=test/ml_optimal_method  test/ml_optimal_method/runtests.jl
#   test/jl.sh --project=test/minkdecomp         test/minkdecomp/runtests.jl
#   test/jl.sh --project=test/rootisolation_branch test/rootisolation_branch/runtests.jl

using Test
using alcyon

@testset "alcyon" begin
    for f in ("toplevel.jl", "symbolics.jl", "algebra.jl", "linearalgebra.jl",
              "geometry.jl", "polyhedra.jl", "ai.jl")
        include(joinpath(@__DIR__, "core", f))
    end
    @testset "Citation (packages/Citation)" begin
        include(joinpath(@__DIR__, "..", "packages", "Citation", "test", "runtests.jl"))
    end
    @testset "MathData (packages/MathData)" begin
        include(joinpath(@__DIR__, "..", "packages", "MathData", "test", "runtests.jl"))
    end
    include(joinpath(@__DIR__, "gizem.jl"))
end
