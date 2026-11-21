# Tests for the matrix types of alcyon.LinearAlgebra (packages/LinearAlgebra/matrix.jl,
# symbolic_matrix.jl; formerly src/LinearAlgebra/*.jl). Original authors: Zafeirakis
# Zafeirakopoulos (alcyon.jl), Gizem Sungu (SymbolicMatrix). From test/core/linearalgebra.jl
# (concept-placement pass, 2026).

using Test
using alcyon

@testset "alcyon.LinearAlgebra: matrices" begin
    L = alcyon.LinearAlgebra

    @testset "matrix / vector placeholders and SymbolicMatrix" begin
        # fixed in consolidation step 2: the module's own (empty) types were called Matrix and
        # Vector and shadowed Base.Matrix / Base.Vector inside the module; renamed.
        @test L.Matrix === Base.Matrix
        @test L.Vector === Base.Vector
        @test L.AlcyonMatrix{Int}() isa L.AbstractAlcyonMatrix
        @test L.AlcyonVector{Int}() isa L.AbstractAlcyonVector
        @test isabstracttype(L.AbstractSparseMatrix)
        sm = L.SymbolicMatrix(alcyon.Symbolics.Case[], 2, 3)
        @test sm isa L.AbstractAlcyonMatrix
        @test (sm.m, sm.n) == (2, 3)
    end
end
