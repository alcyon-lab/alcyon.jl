# Tests for the matrix types of alcyon.LinearAlgebra (src/LinearAlgebra/matrix.jl,
# symbolic_matrix.jl; formerly src/LinearAlgebra/*.jl). Authors of the tested code: Zafeirakis
# Zafeirakopoulos (alcyon.jl), Gizem Sungu (SymbolicMatrix); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos. From
# test/core/linearalgebra.jl (concept-placement pass, 2026).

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
        sm = L.SymbolicMatrix(L.Case[], 2, 3)
        @test sm isa L.AbstractAlcyonMatrix
        @test (sm.m, sm.n) == (2, 3)
    end

    # from packages/Symbolic/test/gizem.jl (concept-placement pass, 2026): gizem's
    # Structures.SymbolicMatrix (Gizem Sungu) is merged into alcyon.LinearAlgebra.SymbolicMatrix
    @testset "SymbolicMatrix of a Case" begin
        S = alcyon.LinearAlgebra   # the piecewise structures (alcyon.Symbolic until 2026)
        @test isdefined(L, :SymbolicMatrix)
        cond = S.createCondition(S.createConstraint(:(i == j)))
        case = S.Case(S.createCaseValue(:(i + j), Symbol[]), S.createIndexSet(cond))
        M = L.SymbolicMatrix([case], 3, 3)
        @test M.m == 3 && M.n == 3
        @test length(M.cases) == 1
        # mutable structs
        M.m = 4
        @test M.m == 4
    end
end
