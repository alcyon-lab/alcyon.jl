# Tests of alcyon.AI (packages/AI), one file per topic, each run in its own module:
#   autoencoders.jl        Autoencoder2 (was test/core/ai.jl)
#   method_selection.jl    jin Hussein's method selection ("ML optimal method"; was
#                          test/ml_optimal_method/runtests.jl, in its own environment; since
#                          consolidation step 5 the code is a topic file of alcyon.AI and Flux
#                          a dependency of alcyon, so the tests run here; ml_optimal_method.jl
#                          until the concept-placement pass)
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("autoencoders.jl", "method_selection.jl")
    m = Module(Symbol("AI_test_", replace(splitext(f)[1], r"[^A-Za-z0-9]" => "_")))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "AI/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
