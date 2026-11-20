# Tests for alcyon.AI's Autoencoder2 (packages/AI/AI.jl, autoencoders.jl; uses Flux).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). Was test/core/ai.jl until
# consolidation step 5 (the code was src/AI.jl, src/AI/Autoencoders.jl).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. packages/AI/test/runtests.jl

using Test
using alcyon

@testset "alcyon.AI" begin
    @test isdefined(alcyon.AI, :Autoencoder2)
    @test fieldnames(alcyon.AI.Autoencoder2) == (:ae,)
    # Autoencoder2 called Flux.RNN(in, out, activation); Flux >= 0.15 changed the API to
    # RNN(in => out, σ), so construction failed with a MethodError (the @test_throws that
    # pinned this is replaced by the correct behaviour).
    @test (try alcyon.AI.Autoencoder2(3, 2) isa alcyon.AI.Autoencoder2 catch; false end)   # fixed in consolidation step 5
    ae = alcyon.AI.Autoencoder2(3, 2)
    Flux = alcyon.AI.Flux
    @test ae.ae isa Flux.RNN
    @test size(ae.ae(rand(Float32, 3, 5))) == (2, 5)       # 3 inputs -> 2 outputs, a sequence of 5
end
