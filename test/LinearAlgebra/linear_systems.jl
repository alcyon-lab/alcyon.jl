# Tests for the linear systems of alcyon.LinearAlgebra (src/LinearAlgebra/linear_system.jl;
# formerly src/LinearAlgebra/LinearSystem.jl). Original author: Zafeirakis Zafeirakopoulos
# (alcyon.jl). Until the concept-placement pass (2026) this was test/core/linearalgebra.jl
# (moved with git mv; its matrix tests are in matrices.jl). solve(::LinearSystem{ZZ,NN}) is
# Polyhedral Omega, src/LinearAlgebra/polyhedral_omega.jl (tested in
# test/LinearAlgebra/polyhedral_omega.jl), and solve(::LinearSystem{ZZ,NN}, f, values) integer
# optimization, added by alcyon.Optimization (test/Optimization/); solve(::LinearSystem{Symbolic{ZZ},NN},
# values), Polyhedral Omega with a symbolic right-hand side, is tested in
# test/LinearAlgebra/polyhedral_omega_parametric.jl.

using Test
using alcyon

@testset "alcyon.LinearAlgebra: linear systems" begin
    L = alcyon.LinearAlgebra
    Al = alcyon.Algebra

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
        # the stub over fields, Polyhedral Omega (polyhedral_omega.jl; with a symbolic
        # right-hand side since 2026) and integer optimization (alcyon.Optimization, 2026; also
        # with a symbolic right-hand side)
        @test length(methods(L.solve)) == 5
        @test hasmethod(L.solve, Tuple{L.LinearSystem{alcyon.Arithmetic.Symbolic{Al.ZZ},Al.NN},Vector{Dict{Symbol,Int}}})
        @test hasmethod(L.solve, Tuple{L.LinearSystem{alcyon.Arithmetic.Symbolic{Al.ZZ},Al.NN},Vector{Int},Vector{Dict{Symbol,Int}}})
        # Gaussian elimination over fields is a stub that always returns true
        F = Al.AbstractField
        S = L.LinearSystem{F,F}(zeros(Int, 0, 0), Int[], Bool[])
        @test L.solve(S) === true
        # fixed in consolidation step 2: solve(::LinearSystem{ZZ,NN}) was unreachable and used
        # undefined names; it now calls Polyhedral Omega. 2026: it returns the generating
        # function of the solutions (the (cones, fpps, r) of before are its outputs :cones and
        # :fraction)
        @test (try L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true])) isa Al.RationalGeneratingFunction catch; false end)
        # x1 + x2 = 2, x >= 0: the solutions (0,2), (1,1), (2,0)
        r = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]); output = :fraction)
        r2 = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1; -1 -1], [2, -2]); output = :fraction)
        @test r == r2
        @test alcyon.Geometry.count_lattice_points(L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]))) == 3
        cones, fpps = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]); output = :cones)
        @test cones isa alcyon.Geometry.CombinationOfCones
        # x1 + x2 >= 2 has infinitely many solutions; a generating function is still returned
        @test L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2])) isa Al.RationalGeneratingFunction
    end
end
