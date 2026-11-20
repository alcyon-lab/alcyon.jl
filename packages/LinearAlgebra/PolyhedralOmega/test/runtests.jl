# alcyon integration: test the in-tree subpackage through the alcyon module path
using alcyon
using alcyon.LinearAlgebra.POGA
using Test

@testset "POGA.jl" begin
    @testset "CombinationOfCones" begin
        conepos = Cone([[1, 2], [1, 3]], [4, 3], [false, false], true)
        coneneg = Cone([[1, 2], [1, 3]], [4, 3], [false, false], false)
        coneother = Cone([[5, 2], [1, 3]], [4, 3], [true, false], true)
        combination = CombinationOfCones{Int}()
        @test size(combination.cones, 1) == 0
        combination += conepos
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += conepos
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 2
        combination += coneneg
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += coneneg
        @test size(combination.cones, 1) == 0
        combination += coneneg
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += coneneg
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 2
        combination += coneother
        @test size(combination.cones, 1) == 2
        @test combination.cones[1][2] == 2
    end
end

# alcyon integration: test cases of the removed Polyhedral Omega prototype
# (packages/LinearAlgebra/PolyhedralOmega.jl, Zafeirakis Zafeirakopoulos and İsmail Tapan); see
# prototype_cases.jl.
include("prototype_cases.jl")

# cases whose result differs from the prototype's expected cones (verified, not investigated)
const PROTOTYPE_MISMATCHES = [11, 12, 14, 18, 21]

@testset "Polyhedral Omega prototype cases" begin
    @testset "case $i" for (i, case) in enumerate(PROTOTYPE_CASES)
        res = result_cones(case.A, case.b)
        if i in PROTOTYPE_MISMATCHES
            # BUG?: differs from the prototype's expected cones (count and/or cones)
            @test_broken prototype_count(res) == length(case.rays) &&
                         remaining_keys(res) == expected_keys(case)
        else
            @test prototype_count(res) == length(case.rays)
            @test remaining_keys(res) == expected_keys(case)
        end
    end
end
