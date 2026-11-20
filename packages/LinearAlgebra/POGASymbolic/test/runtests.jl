# alcyon integration: test the in-tree subpackage through the alcyon module path
# Consolidation step 1: POGASymbolic uses the shared PolyhedralCone of alcyon.Geometry (its own
# Cone copy was removed; `POGASymbolic.Cone` is a deprecated alias).
using alcyon
using alcyon.LinearAlgebra.POGASymbolic
using Test
const Symbolics = alcyon.LinearAlgebra.POGASymbolic.Symbolics   # (not in the test environment)

@testset "POGA.jl" begin
    @testset "CombinationOfCones" begin
        conepos = PolyhedralCone([[1, 2], [1, 3]], [4, 3], [false, false], true)
        coneneg = PolyhedralCone([[1, 2], [1, 3]], [4, 3], [false, false], false)
        coneother = PolyhedralCone([[5, 2], [1, 3]], [4, 3], [true, false], true)
        combination = CombinationOfCones{Int}()
        @test size(combination.cones, 1) == 0
        combination += conepos
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += conepos
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 2
        # Opposite-sign copies of the same cone did not cancel, because POGASymbolic's Cone ==
        # compared the rays with `.===` (Ray structs holding vectors: identity); the counts below
        # were recorded as @test_broken. Fixed in consolidation step 1 (shared PolyhedralCone ==).
        combination += coneneg
        @test size(combination.cones, 1) == 1   # fixed in consolidation step 1
        @test combination.cones[1][2] == 1   # fixed in consolidation step 1
        combination += coneneg
        @test size(combination.cones, 1) == 0   # fixed in consolidation step 1
        combination += coneneg
        @test size(combination.cones, 1) == 1   # fixed in consolidation step 1
        @test combination.cones[1][2] == 1   # fixed in consolidation step 1
        combination += coneneg
        @test size(combination.cones, 1) == 1   # fixed in consolidation step 1
        @test combination.cones[1][2] == 2
        combination += coneother
        @test size(combination.cones, 1) == 2   # fixed in consolidation step 1
        @test combination.cones[1][2] == 2
    end

    @testset "Num cones (consolidation step 1)" begin
        Symbolics.@variables α
        c1 = PolyhedralCone{Number}([[1, 0], [0, 1]], Number[α, 0])
        c2 = PolyhedralCone{Number}([[2, 0], [0, 1]], Number[α, 0])
        @test c1 == c2 && hash(c1) == hash(c2)
        @test c1 != PolyhedralCone{Number}([[1, 0], [0, 1]], Number[α + 1, 0])
        s = alcyon.Geometry.substitute_cone(c1, Dict(α => 3))
        @test s == PolyhedralCone([[1, 0], [0, 1]], [3, 0])
        @test POGASymbolic.Cone === alcyon.Geometry.PolyhedralCone
        # cancellation with a symbolic apex
        comb = CombinationOfCones{Number}() + c1
        comb += PolyhedralCone{Number}([[1, 0], [0, 1]], Number[α, 0], [false, false], false)
        @test isempty(comb.cones)
    end
end
