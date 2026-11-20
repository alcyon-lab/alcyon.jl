# Tests of Polyhedral Omega (POGA, İsmail Tapan): packages/LinearAlgebra/polyhedral_omega.jl and
# the cones it uses (packages/Geometry/cones.jl).
# Consolidation step 1: moved from packages/LinearAlgebra/PolyhedralOmega/test/runtests.jl; the
# names come from their new homes (alcyon.Geometry: PolyhedralCone (was POGA.Cone),
# CombinationOfCones, EliminateCoordinates; alcyon.Symbolic: Value; alcyon.LinearAlgebra:
# MacmahonLifting, PolyhedralOmega).
using alcyon
using alcyon.Geometry: PolyhedralCone, CombinationOfCones
using Test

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

# cases whose result differs from the prototype's expected cones (consolidation step 4: they are
# equivalent decompositions, with the same generating function; see the end of this file)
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

# Consolidation step 4: the mismatching cases are equivalent decompositions. The cones left
# after the elimination differ from the prototype's expected ones, but their signed generating
# functions (alcyon.Algebra.RationalGeneratingFunction) are the same rational function as the
# expected cones' for some choice of signs (the cases do not record the signs): found by exact
# evaluation at three points, confirmed at three more. (Comparing AbstractAlgebra fractions is
# too slow here: the rays have entries in the hundreds.)
@testset "prototype mismatches: same generating function (consolidation step 4)" begin
    A_ = alcyon.Algebra
    tointvec(v) = (q = Rational{BigInt}.(rationalize.(v)); Int.(q .* reduce(lcm, denominator.(q))))
    @testset "case $i" for i in PROTOTYPE_MISMATCHES
        case = PROTOTYPE_CASES[i]
        ours = sum(alcyon.Geometry.generating_function(c) for c in result_cones(case.A, case.b))
        expected = [alcyon.Geometry.generating_function(PolyhedralCone(tointvec.(case.rays[j]),
                        Rational{BigInt}.(rationalize.(case.apex[j])), case.openness[j]))
                    for j in eachindex(case.rays)]
        d = A_.nvars(ours)
        P = [[2 // 3, 3 // 5, 5 // 7, 7 // 11][1:d], [3 // 7, 2 // 9, 4 // 5, 1 // 3][1:d],
             [5 // 2, 7 // 3, 1 // 4, 9 // 5][1:d]]
        vo = [A_.evaluate(ours, p) for p in P]
        signs = findfirst(s -> [sum(si * A_.evaluate(g, p) for (si, g) in zip(s, expected)) for p in P] == vo,
                          vec(collect(Iterators.product(fill((1, -1), length(expected))...))))
        @test signs !== nothing
        s = vec(collect(Iterators.product(fill((1, -1), length(expected))...)))[signs]
        e = sum(si * g for (si, g) in zip(s, expected))
        for p in ([1 // 2, 2 // 7, 3 // 11, 5 // 3][1:d], [-1 // 3, 4 // 9, 6 // 5, 2][1:d], [7 // 8, -5 // 6, 3, 1 // 9][1:d])
            @test A_.evaluate(e, p) == A_.evaluate(ours, p)
        end
    end
end
