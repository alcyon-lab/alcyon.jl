# Tests for alcyon.AI (src/AI.jl, src/AI/Autoencoders.jl; uses Flux).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/ai.jl

using Test
using alcyon

@testset "alcyon.AI" begin
    @test isdefined(alcyon.AI, :Autoencoder2)
    @test fieldnames(alcyon.AI.Autoencoder2) == (:ae,)
    # BUG: Autoencoder2 calls Flux.RNN(in, out, activation); Flux >= 0.15 changed the API to
    # RNN(in => out, σ), so construction fails with a MethodError.
    @test_broken (try alcyon.AI.Autoencoder2(3, 2) isa alcyon.AI.Autoencoder2 catch; false end)
    @test_throws MethodError alcyon.AI.Autoencoder2(3, 2)
end
