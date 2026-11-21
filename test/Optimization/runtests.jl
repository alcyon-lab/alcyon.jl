# Tests of alcyon.Optimization (src/Optimization): the skeleton loads and is empty.
# Authors of the tested code: Zafeirakis Zafeirakopoulos (alcyon; first in Sena Erdoğan's
# commit c74b82c); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.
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
