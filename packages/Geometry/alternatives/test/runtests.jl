# Tests for the alternative Minkowski decomposition / chamber complex of XLVII-47 (alcyon-lab
# branch minkDecomp): packages/Geometry/alternatives/ChamberComplex.jl and
# packages/Geometry/alternatives/{MinkowskiDecomposition,MinDecompChamber}.jl (formerly
# src/ChamberComplex/ and src/MinkowskiDecomp/; this file was test/minkdecomp/runtests.jl,
# moved in consolidation step 3). Original author: XLVII-47.
#
# Run (own test environment: the Project.toml in this folder, which was test/minkdecomp/
# until consolidation step 5; the packages it needs are not dependencies of alcyon):
#        test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl
#
# The files are not loaded by alcyon (ChamberComplex.jl defines methods of Base.issubset on
# Polyhedra.jl types, i.e. type piracy, and a function `last` shadowing Base.last); they are
# included into a sandbox module here.
# ChamberComplex.jl needs Polyhedra, CDDLib, AbstractAlgebra, Combinatorics (this env).
# MinkowskiDecomp/*.jl needs Oscar, which is NOT installed (too heavy for the test machine),
# so that part is recorded as @test_broken below.

using Test
using LinearAlgebra
using Polyhedra
import CDDLib

const ALTERNATIVES = normpath(joinpath(@__DIR__, ".."))   # packages/Geometry/alternatives

module ChamberSandbox
    include(joinpath(Main.ALTERNATIVES, "ChamberComplex.jl"))
end
const CC = ChamberSandbox

raydirs(p) = sort([Vector{Float64}(r.a) for r in rays(p)])

@testset "minkDecomp branch" begin

    @testset "ChamberComplex.jl" begin
        lib = CC.lib
        @test lib isa CDDLib.Library

        @testset "find_Is" begin
            Is = CC.find_Is([1, 2], 3)
            @test length(Is) == 3
            @test all(r -> r isa Polyhedra.Ray, Is)
            # unit rays e_i for i not in S, zero rays for i in S
            @test [Vector(r.a) for r in Is] == [[0, 0, 0], [0, 0, 0], [0, 0, 1]]
            @test [Vector(r.a) for r in CC.find_Is([2], 2)] == [[1, 0], [0, 0]]
        end

        @testset "CheckR" begin
            A = [1 0; 0 1; 1 1]
            @test CC.CheckR(A, []) == false               # no rays
            @test CC.CheckR(A, [[1, 0, 0]]) == true
            @test CC.CheckR(A, [[-1, -1, -1]]) == true
            B = reshape([1, -1], 2, 1)                     # x <= -1 and -x <= -1: empty
            @test CC.CheckR(B, [[-1, -1]]) == false
            @test CC.CheckR(B, [[1, 1], [-1, -1]]) == false
            @test CC.CheckR(B, [[1, 1]]) == true
        end

        @testset "issubseth / issubsetv / issubset on representations" begin
            p = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            q = polyhedron(vrep([[0, 0], [2, 0], [0, 2]]), lib)
            @test CC.issubseth(p, hrep(q))
            @test !CC.issubseth(q, hrep(p))
            @test CC.issubsetv(vrep(p), q)
            @test !CC.issubsetv(vrep(q), p)
            @test issubset(vrep(p), hrep(q))
            @test !issubset(vrep(q), hrep(p))
            # BUG: the file's Base.issubset(::Polyhedra.Polyhedron, ::Polyhedra.Polyhedron, args...)
            # is ambiguous with Polyhedra's issubset(::Rep, ::HRep; ...) in current Polyhedra,
            # so comparing two polyhedra (as `last` does) throws a MethodError.
            @test_broken (try issubset(p, q) catch; false end)
            @test_throws MethodError issubset(p, q)
        end

        @testset "powerset_f / helper on A = [1 0; 0 1; 1 1]" begin
            # This reproduces the body of ChamberComplex(A), with the right kernel of A'
            # (spanned by (1, 1, -1)) given by hand, since the AbstractAlgebra part is broken.
            A = [1 0; 0 1; 1 1]
            m, d = size(A)
            Acol = [Polyhedra.Line(A[:, y]) for y in 1:d]
            cones = [polyhedron(vrep(Acol, CC.find_Is(s, m)), lib) for s in CC.powerset(1:m, d, d)]
            @test length(cones) == 3
            RK = polyhedron(vrep([Polyhedra.Line([1, 1, -1])]), lib)
            D = Dict()
            CC.powerset_f(cones, RK, A, D)
            @test collect(keys(D)) == [1]                  # only 1-dimensional chambers
            @test length(D[1]) == 4
            for ch in D[1]
                @test Polyhedra.dim(ch) == 1
                rs = raydirs(ch)
                @test length(rs) == 1
                @test rs[1] ≈ [1, 1, -1] || rs[1] ≈ [-1, -1, 1]
            end
            @test count(ch -> raydirs(ch)[1] ≈ [1, 1, -1], D[1]) == 3
        end

        @testset "last (removal of contained chambers)" begin
            @test CC.last(Any[0, 0]) == Any[]              # zero entries are dropped
            p = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            q = polyhedron(vrep([[0, 0], [2, 0], [0, 2]]), lib)
            # BUG: fails because of the issubset ambiguity above.
            @test_broken (try length(CC.last(Any[q, p])) == 1 catch; false end)
        end

        @testset "ChamberComplex(A)" begin
            # BUG: uses AbstractAlgebra.MatrixSpace and right_kernel, which current AbstractAlgebra
            # removed (now matrix_space / kernel(...; side = :right)) -> UndefVarError.
            @test !isdefined(CC.AbstractAlgebra, :MatrixSpace)
            @test_broken (try CC.ChamberComplex([1 0; 0 1; 1 1]) isa AbstractVector catch; false end)
            @test_throws UndefVarError CC.ChamberComplex([1 0; 0 1; 1 1])
            # BUG: for rank-deficient A it calls `printf`, which does not exist in Julia.
            @test_broken (try CC.ChamberComplex([1 1; 1 1; 0 0]); true catch; false end)
            @test_throws UndefVarError CC.ChamberComplex([1 1; 1 1; 0 0])
        end
    end

    @testset "MinkowskiDecomp/*.jl (needs Oscar)" begin
        # Oscar not installed: too heavy for the test machine.
        # MinDecompChamber.jl and MinkowskiDecomposition.jl both start with `using Oscar`
        # (and use the old Oscar/AbstractAlgebra API: PolynomialRing, MatrixSpace, right_kernel,
        # P.FACETS, cube(i).pm_polytope), so they cannot be loaded or tested here.
        @test_broken Base.find_package("Oscar") !== nothing
    end
end
