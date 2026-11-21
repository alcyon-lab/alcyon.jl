# Tests of Polyhedral Omega (src/Combinatorics/polyhedral_omega.jl). Until the
# concept-placement pass (2026) this was test/LinearAlgebra/runtests.jl (moved with
# git mv): Polyhedral Omega was alcyon.LinearAlgebra.PolyhedralOmega, which is now a deprecated
# binding (tested below); MacmahonLifting is in alcyon.Geometry.
# Authors of the tested code: İsmail Tapan (POGA) and Zafeirakis Zafeirakopoulos (the PO
# prototype, consolidation); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const AbstractAlgebra = alcyon.Algebra.AbstractAlgebra   # (not in the test environment)

include("polyhedral_omega_prototype.jl")

const LA = alcyon.Combinatorics   # Polyhedral Omega (was alcyon.LinearAlgebra)
const G = alcyon.Geometry

# the polynomial ring the generating functions live in (AbstractAlgebra caches it)
ring(n) = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$(i)" for i in 1:n])

@testset "Polyhedral Omega (consolidation step 1)" begin
    @testset "MacmahonLifting" begin
        A = alcyon.Symbolic.Value[1 1]
        b = alcyon.Symbolic.Value[3]
        c = G.MacmahonLifting(A, b)
        @test c isa G.PolyhedralCone{alcyon.Symbolic.Value}
        @test [r.direction for r in c.rays] == [[0, 1, 1], [1, 0, 1]]
        @test c.apex == [0, 0, -3]
        @test c.openness == [false, false]
        # with an objective: a symbolic apex entry
        cf = G.MacmahonLifting(A, b, alcyon.Symbolic.Value[2, 5]; symbol = :t)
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
        # the deprecated alcyon.LinearAlgebra paths (concept-placement pass)
        @test alcyon.LinearAlgebra.PolyhedralOmega === LA.PolyhedralOmega
        @test alcyon.LinearAlgebra.polyhedral_omega === LA.polyhedral_omega
        @test alcyon.LinearAlgebra.MacmahonLifting === G.MacmahonLifting
        @test alcyon.LinearAlgebra.POGA === LA.POGA
        @test alcyon.LinearAlgebra.POGA.MacmahonLifting === G.MacmahonLifting
        @test alcyon.LinearAlgebra.PolyhedralOmega(A, b)[3] == r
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

@testset "Polyhedral Omega: RationalGeneratingFunction output (consolidation step 4)" begin
    A_ = alcyon.Algebra
    brute(A, b, B) = [x for x in Iterators.product(fill(0:B, size(A, 2))...) if all(A * collect(x) .>= b)]
    for (A, b, B) in (([1 1; -1 -1], [3, -3], 3),          # x1 + x2 = 3: 4 solutions
                      ([-1 -1], [-2], 2),                  # x1 + x2 ≤ 2: 6
                      ([-1 0; 0 -1], [-2, -3], 3),         # the box [0,2] x [0,3]: 12
                      ([-1 -2], [-4], 4),                  # x1 + 2 x2 ≤ 4: 9
                      ([-2 -3; 1 -1], [-12, -2], 6),       # 2x1 + 3x2 ≤ 12, x1 - x2 ≥ -2
                      ([-1 -1 -1], [-2], 2),               # x1 + x2 + x3 ≤ 2: 10
                      ([1 2 3; -1 -2 -3], [6, -6], 6))     # x1 + 2x2 + 3x3 = 6: 7
        gf = LA.polyhedral_omega(A, b)
        @test gf isa A_.RationalGeneratingFunction
        sols = brute(A, b, B)
        @test A_.count_lattice_points(gf) == length(sols)
        # the generating function is Σ_solutions x^x: exact values at a point
        pt = [2 // 3, 3 // 5, 5 // 7][1:size(A, 2)]
        @test A_.evaluate(gf, pt) == sum(prod(pt .^ collect(s)) for s in sols)
        # PolyhedralOmega's fraction is the same function
        _, _, r = LA.PolyhedralOmega(A, b)
        @test r == A_.to_fraction(gf)
    end
    # with an objective: the generating functions for each value of α
    rs = LA.polyhedral_omega([1 1; -1 -1], [3, -3], [1, 2], [0, 1])
    @test length(rs) == 2 && all(r -> r isa A_.RationalGeneratingFunction, rs)
    @test A_.count_lattice_points(rs[1]) == 4
    @test A_.to_fraction(rs[2]) == LA.PolyhedralOmega([1 1; -1 -1], [3, -3], [1, 2], [0, 1])[3][2]
end

@testset "Polyhedral Omega: the :string output (POGA's string, integer ray exponents)" begin
    # Equivalent to POGA's string, not identical: POGA printed the (rational) entries of the rays
    # as they were stored, "(1 - (x1^(0//1) * x2^(1//1)))"; alcyon prints integers (review of
    # 2026: the docstrings say so). The numerator exponents were integers in POGA too.
    s = LA.PolyhedralOmega([1 0; 0 1], [0, 0]; output = :string)[3]
    @test s == "((x1^(0) * x2^(0)))/((1 - (x1^(0) * x2^(1))) * (1 - (x1^(1) * x2^(0))))"
    poga = "((x1^(0) * x2^(0)))/((1 - (x1^(0//1) * x2^(1//1))) * (1 - (x1^(1//1) * x2^(0//1))))"
    @test replace(poga, r"(-?\d+)//1\b" => s"\1") == s
    @test LA.PolyhedralOmega([1 1; -1 -1], [3, -3]; output = :string)[3] ==
          "((x1^(0) * x2^(3)))/((1 - (x1^(0) * x2^(1))) * (1 - (x1^(1) * x2^(-1)))) + " *
          "-(((x1^(4) * x2^(-1)))/((1 - (x1^(1) * x2^(-1))) * (1 - (x1^(1) * x2^(0))))) + " *
          "-(((x1^(0) * x2^(4)))/((1 - (x1^(0) * x2^(1))) * (1 - (x1^(1) * x2^(-1))))) + " *
          "((x1^(5) * x2^(-1)))/((1 - (x1^(1) * x2^(-1))) * (1 - (x1^(1) * x2^(0))))"
end
