# Tests for alcyon.LinearAlgebra (src/LinearAlgebra.jl, src/LinearAlgebra/*.jl).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/linearalgebra.jl

using Test
using alcyon

@testset "alcyon.LinearAlgebra" begin
    L = alcyon.LinearAlgebra
    Al = alcyon.Algebra

    @testset "Matrix / Vector / SymbolicMatrix placeholders" begin
        # NOTE: inside this module `Matrix` and `Vector` are the module's own (empty) types,
        # shadowing Base.Matrix / Base.Vector.
        @test L.Matrix !== Base.Matrix
        @test L.Matrix{Int}() isa L.AbstractMatrix
        @test L.Vector{Int}() isa L.AbstractVector
        @test isabstracttype(L.AbstractSparseMatrix)
        sm = L.SymbolicMatrix(alcyon.Symbolics.Case[], 2, 3)
        @test sm isa L.AbstractMatrix
        @test (sm.m, sm.n) == (2, 3)
    end

    @testset "LinearSystem" begin
        # the default constructor only accepts the module's own placeholder Matrix/Vector
        S = L.LinearSystem{Int,Int}(L.Matrix{Int}(), L.Vector{Int}(), L.Vector{Bool}())
        @test S isa L.LinearSystem{Int,Int}
        @test fieldtypes(L.LinearSystem{Int,Int}) == (L.Matrix{Int}, L.Vector{Int}, L.Vector{Bool})
        # BUG: because of the shadowing, a LinearSystem cannot hold real (Base) matrices.
        @test_broken (try L.LinearSystem{Int,Int}([1 2; 3 4], [1, 2], [true, true]) isa L.LinearSystem catch; false end)
        # BUG: the outer constructors LinearSystem{coefficientDomain,solutionDomain}(A,b,e) and
        # LinearSystem{ZZ,NN}(A,b,e) call `new` outside an inner constructor -> UndefVarError.
        @test_broken (try L.LinearSystem{Al.ZZ,Al.NN}(L.Matrix{Al.ZZ}(), L.Vector{Al.ZZ}(), L.Vector{Bool}()) isa L.LinearSystem catch; false end)
        @test_throws UndefVarError L.LinearSystem{Al.ZZ,Al.NN}(L.Matrix{Al.ZZ}(), L.Vector{Al.ZZ}(), L.Vector{Bool}())
        @test_throws UndefVarError L.LinearSystem{Al.Ring,Al.Group}([1 2], [1], [true])
    end

    @testset "solve" begin
        @test length(methods(L.solve)) == 2
        # Gaussian elimination over fields is a stub that always returns true
        F = Al.AbstractField
        S = L.LinearSystem{F,F}(L.Matrix{F}(), L.Vector{F}(), L.Vector{Bool}())
        @test L.solve(S) === true
        # BUG: solve(::LinearSystem{ZZ,NN}) (Polyhedral Omega / MacMahon lifting) is unreachable
        # (no LinearSystem{ZZ,NN} can be built, see above) and its body uses undefined names
        # `sizeA`, `I`, `A`, `b`; it always returns false anyway.
        @test_broken (try L.solve(L.LinearSystem{Al.ZZ,Al.NN}(L.Matrix{Al.ZZ}(), L.Vector{Al.ZZ}(), L.Vector{Bool}())) isa Bool catch; false end)
    end
end
