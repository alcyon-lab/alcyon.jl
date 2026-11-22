# Tests of the Symbolics.jl output of Polyhedral Omega (`solve(S; output = :symbolics)`,
# src/LinearAlgebra/polyhedral_omega.jl), formerly the tests of the Symbolics.jl version of
# İsmail Tapan's Polyhedral Omega implementation (github.com/ismltpn/POGA, branch `symbolic.jl`),
# packages/LinearAlgebra/POGASymbolic/test/runtests.jl (moved with git mv). Since the
# concept-placement pass (2026) that version is merged into the one Polyhedral Omega
# (`output = :symbolics`); the `Num` substitution is in alcyon.Geometry, CallableRationalFunction
# in alcyon.Algebra. 2026: the tests call alcyon's API (they ran through a deprecated alias
# module of the upstream package, removed; the checks are the same); the tests with an objective
# are in test/Optimization/integer_optimization.jl.
# Consolidation step 1: the cones are the shared PolyhedralCone of alcyon.Geometry (the copy of
# that version was removed).
using alcyon
using alcyon.Geometry: PolyhedralCone, CombinationOfCones
using alcyon.Algebra: CallableRationalFunction
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN
using Test
const Symbolics = alcyon.Geometry.Symbolics   # (not in the test environment)
const LA = alcyon.LinearAlgebra   # Polyhedral Omega: LA.solve

system(A, b) = LinearSystem{ZZ,NN}(A, b)

@testset "Polyhedral Omega implementation's tests (Symbolics.jl version)" begin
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
        # Opposite-sign copies of the same cone did not cancel, because the Cone == of the
        # Symbolics.jl version compared the rays with `.===` (Ray structs holding vectors:
        # identity); the counts below were recorded as @test_broken. Fixed in consolidation
        # step 1 (shared PolyhedralCone ==).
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
        # cancellation with a symbolic apex
        comb = CombinationOfCones{Number}() + c1
        comb += PolyhedralCone{Number}([[1, 0], [0, 1]], Number[α, 0], [false, false], false)
        @test isempty(comb.cones)
    end
end

@testset "CallableRationalFunction wraps a RationalGeneratingFunction (consolidation step 4)" begin
    # x1 + x2 = 3: the generating function x1^3 + x1^2 x2 + x1 x2^2 + x2^3
    r = LA.solve(system([1 1; -1 -1], [3, -3]); output = :symbolics)
    @test r isa CallableRationalFunction
    gf = alcyon.Algebra.RationalGeneratingFunction(r)
    @test gf isa alcyon.Algebra.RationalGeneratingFunction
    @test alcyon.Algebra.count_lattice_points(gf) == 4
    @test alcyon.Algebra.to_fraction(gf) == LA.solve(system([1 1; -1 -1], [3, -3]); output = :fraction)
    # calling it substitutes values in the Symbolics expression
    v = Symbolics.value(Symbolics.simplify(r(2, 3)))
    @test v == 8 + 12 + 18 + 27
    @test Symbolics.value(Symbolics.simplify(r(1 // 2, 1 // 3))) == alcyon.Algebra.evaluate(gf, [1 // 2, 1 // 3])
    # at a pole of a single term (x2 = 1) the exact evaluation takes the limit; substituting in
    # the Symbolics expression does not (it gives 7//8 here)
    @test alcyon.Algebra.evaluate(gf, [1 // 2, 1]) == 1 // 8 + 1 // 4 + 1 // 2 + 1
    # built from an expression (the old form): no generating function
    Symbolics.@variables z
    @test_throws ArgumentError alcyon.Algebra.RationalGeneratingFunction(CallableRationalFunction(z^2, [z]))
end

@testset "the Symbolics.jl version merged into Polyhedral Omega (concept-placement pass)" begin
    S = system([1 1; -1 -1], [3, -3])
    r = LA.solve(S; output = :symbolics)
    @test r isa alcyon.Algebra.CallableRationalFunction
    @test alcyon.Algebra.RationalGeneratingFunction(r) == LA.solve(S; output = :generating_function)
    @test Symbolics.value(Symbolics.simplify(r(2, 3))) == 8 + 12 + 18 + 27
    # its variables are x[1:n], the variables of the solution (2026; they were x[1:n+m])
    @test length(r.variables) == 2
    @test LA.solve(S; output = :string) isa String
    @test_throws ArgumentError LA.solve(S; output = :nothing)
end
