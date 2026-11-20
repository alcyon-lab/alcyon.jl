# Tests of alcyon.Optimization (packages/Optimization): the skeleton loads and is empty.
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
using Test
using alcyon

@testset "Optimization (skeleton)" begin
    O = alcyon.Optimization
    @test O isa Module
    # nothing is defined yet (no abstract types either; the docstring's ##meta# binding aside)
    @test filter(n -> !startswith(string(n), "#"), setdiff(names(O; all = true), [:Optimization, :eval, :include])) == []
    @test names(O) == [:Optimization]
    @test occursin("skeleton", string(Base.Docs.doc(Base.Docs.Binding(alcyon, :Optimization))))
end
