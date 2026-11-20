# Tests for alcyon.LinearAlgebra (packages/LinearAlgebra/LinearAlgebra.jl, matrix.jl,
# linear_system.jl, symbolic_matrix.jl; formerly src/LinearAlgebra.jl, src/LinearAlgebra/*.jl).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/linearalgebra.jl

using Test
using alcyon

@testset "alcyon.LinearAlgebra" begin
    L = alcyon.LinearAlgebra
    Al = alcyon.Algebra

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

    @testset "LinearSystem" begin
        # fixed in consolidation step 2: a LinearSystem holds Julia (Base) matrices
        @test (try L.LinearSystem{Int,Int}([1 2; 3 4], [1, 2], [true, true]) isa L.LinearSystem catch; false end)
        S = L.LinearSystem{Int,Int}([1 2; 3 4], [1, 2])
        @test S isa L.LinearSystem{Int,Int}
        @test S.e == [false, false] && size(S) == (2, 2)
        @test_throws DimensionMismatch L.LinearSystem{Int,Int}([1 2; 3 4], [1], [true])
        # fixed in consolidation step 2: the constructors LinearSystem{C,S}(A, b, e) and
        # LinearSystem{ZZ,NN}(A, b, e) called `new` outside an inner constructor (UndefVarError)
        @test (try L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]) isa L.LinearSystem catch; false end)
        # (formerly pinned: @test_throws UndefVarError for both constructors; they now build a system)
        @test L.LinearSystem{Al.Ring,Al.Group}([1 2], [1], [true]) isa L.LinearSystem{Al.Ring,Al.Group}
    end

    @testset "solve" begin
        @test length(methods(L.solve)) == 2
        # Gaussian elimination over fields is a stub that always returns true
        F = Al.AbstractField
        S = L.LinearSystem{F,F}(zeros(Int, 0, 0), Int[], Bool[])
        @test L.solve(S) === true
        # fixed in consolidation step 2: solve(::LinearSystem{ZZ,NN}) was unreachable and used
        # undefined names; it now calls Polyhedral Omega.
        @test (try L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true])) isa Tuple catch; false end)
        # x1 + x2 = 2, x >= 0: the solutions (0,2), (1,1), (2,0)
        cones, fpps, r = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]))
        _, _, r2 = L.PolyhedralOmega([1 1; -1 -1], [2, -2])
        @test r == r2
        # x1 + x2 >= 2 has infinitely many solutions; a generating function is still returned
        @test L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2])) isa Tuple
    end
end
