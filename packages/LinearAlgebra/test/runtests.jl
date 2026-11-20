# Tests of the code in packages/LinearAlgebra (alcyon.LinearAlgebra): Polyhedral Omega
# (polyhedral_omega.jl). POGASymbolic has its own tests (POGASymbolic/test/runtests.jl); the
# core alcyon.LinearAlgebra placeholders are tested in test/core/linearalgebra.jl.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon
const AbstractAlgebra = alcyon.Geometry.AbstractAlgebra   # (not in the test environment)

include("polyhedral_omega.jl")

const LA = alcyon.LinearAlgebra
const G = alcyon.Geometry

# the polynomial ring the generating functions live in (AbstractAlgebra caches it)
ring(n) = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$(i)" for i in 1:n])

@testset "Polyhedral Omega (consolidation step 1)" begin
    @testset "MacmahonLifting" begin
        A = alcyon.Symbolic.Value[1 1]
        b = alcyon.Symbolic.Value[3]
        c = LA.MacmahonLifting(A, b)
        @test c isa G.PolyhedralCone{alcyon.Symbolic.Value}
        @test [r.direction for r in c.rays] == [[0, 1, 1], [1, 0, 1]]
        @test c.apex == [0, 0, -3]
        @test c.openness == [false, false]
        # with an objective: a symbolic apex entry
        cf = LA.MacmahonLifting(A, b, alcyon.Symbolic.Value[2, 5]; symbol = :t)
        @test cf.apex[3] == alcyon.Symbolic.Value(:t) && cf.apex[3].free == Set([:t])
        @test [r.direction for r in cf.rays] == [[0, 1, 5, 1], [1, 0, 2, 1]]
    end

    # x1 + x2 = 3 (two inequalities), x ≥ 0: the 4 solutions (3,0), (2,1), (1,2), (0,3)
    A = [1 1; -1 -1]
    b = [3, -3]
    S, (x1, x2) = ring(2)
    expected = x1^3 + x1^2 * x2 + x1 * x2^2 + x2^3

    @testset "end to end: x1 + x2 = 3" begin
        cones, fpps, r = LA.PolyhedralOmega(A, b)      # numeric input converted to Values
        @test cones isa G.CombinationOfCones
        @test r == expected // one(S)
        # the number of solutions: the generating function at x = 1
        @test AbstractAlgebra.evaluate(AbstractAlgebra.numerator(r), [1, 1]) //
              AbstractAlgebra.evaluate(AbstractAlgebra.denominator(r), [1, 1]) == 4
        # the same through the deprecated alias module
        @test alcyon.LinearAlgebra.POGA.PolyhedralOmega === LA.PolyhedralOmega
        @test alcyon.LinearAlgebra.POGA.Cone === G.PolyhedralCone
        _, _, r2 = alcyon.LinearAlgebra.POGA.PolyhedralOmega(Matrix{alcyon.Symbolic.Value}(A), Vector{alcyon.Symbolic.Value}(b))
        @test r2 == r
        _, _, s = LA.PolyhedralOmega(A, b; rf_as_string = true)
        @test s isa String && occursin("x1", s)
    end

    @testset "end to end: x1 + x2 = n for several n" begin
        for n in 0:4
            _, _, r = LA.PolyhedralOmega([1 1; -1 -1], [n, -n])
            @test r == sum(x1^i * x2^(n - i) for i in 0:n) // one(S)
        end
        # x1 + x2 ≤ 2 (one inequality): 6 solutions
        _, _, r = LA.PolyhedralOmega([-1 -1], [-2])
        @test r == (1 + x1 + x2 + x1^2 + x1 * x2 + x2^2) // one(S)
    end

    @testset "end to end with an objective: symbolic apex substituted" begin
        # objective f = (1, 2): the third variable marks f·x + α, here for α = 0 and α = 1
        cones, fpps, rs = LA.PolyhedralOmega(A, b, [1, 2], [0, 1])
        T, (y1, y2, y3) = ring(3)
        sols = [(3, 0), (2, 1), (1, 2), (0, 3)]
        for (k, α) in enumerate([0, 1])
            @test rs[k] == sum(y1^a * y2^c * y3^(a + 2c + α) for (a, c) in sols) // one(T)
        end
        # the eliminated cones still carry the symbol α in their apex
        @test any(c -> any(v -> v isa alcyon.Symbolic.Value && !isempty(v.free), c.apex),
                  first.(cones.cones))
    end
end
