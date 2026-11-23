# Tests of Polyhedral Omega (src/LinearAlgebra/polyhedral_omega.jl): the method
# solve(::LinearSystem{ZZ,NN}; output) of alcyon.LinearAlgebra.solve. Until the
# concept-placement pass (2026) this was test/LinearAlgebra/runtests.jl (moved with git mv);
# MacmahonLifting is in alcyon.Geometry. 2026: the tests call `solve` on a LinearSystem{ZZ,NN}
# (they called the removed functions PolyhedralOmega and polyhedral_omega on A, b; the checks are
# the same); the tests with an objective are in test/Optimization/integer_optimization.jl.
# Authors of the tested code: İsmail Tapan (his Polyhedral Omega implementation,
# github.com/ismltpn/POGA) and Zafeirakis Zafeirakopoulos (the PO prototype, consolidation);
# tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const AbstractAlgebra = alcyon.Algebra.AbstractAlgebra   # (not in the test environment)

include("polyhedral_omega_prototype.jl")

const LA = alcyon.LinearAlgebra   # Polyhedral Omega: LA.solve (in alcyon.Combinatorics from the concept-placement pass to 2026)
const G = alcyon.Geometry
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN

# the system A x ≥ b, x ∈ ℕ^n
system(A, b) = LinearSystem{ZZ,NN}(A, b)

# the polynomial ring the generating functions live in (AbstractAlgebra caches it)
ring(n) = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$(i)" for i in 1:n])

@testset "Polyhedral Omega (consolidation step 1)" begin
    @testset "MacmahonLifting" begin
        A = alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}[1 1]
        b = alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}[3]
        c = G.MacmahonLifting(A, b)
        @test c isa G.PolyhedralCone{alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}}
        @test [r.direction for r in c.rays] == [[0, 1, 1], [1, 0, 1]]
        @test c.apex == [0, 0, -3]
        @test c.openness == [false, false]
        # with an objective: a symbolic apex entry
        cf = G.MacmahonLifting(A, b, alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}[2, 5]; symbol = :t)
        @test cf.apex[3] == alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(:t) && cf.apex[3].free == Set([:t])
        @test [r.direction for r in cf.rays] == [[0, 1, 5, 1], [1, 0, 2, 1]]
    end

    # x1 + x2 = 3 (two inequalities), x ≥ 0: the 4 solutions (3,0), (2,1), (1,2), (0,3)
    A = [1 1; -1 -1]
    b = [3, -3]
    S, (x1, x2) = ring(2)
    expected = x1^3 + x1^2 * x2 + x1 * x2^2 + x2^3

    @testset "end to end: x1 + x2 = 3" begin
        cones, fpps = LA.solve(system(A, b); output = :cones)   # numeric input converted to Values
        @test cones isa G.CombinationOfCones
        @test fpps isa Dict && length(fpps) == length(cones.cones)
        r = LA.solve(system(A, b); output = :fraction)
        @test r == expected // one(S)
        # the number of solutions: the generating function at x = 1
        @test AbstractAlgebra.evaluate(AbstractAlgebra.numerator(r), [1, 1]) //
              AbstractAlgebra.evaluate(AbstractAlgebra.denominator(r), [1, 1]) == 4
        # the equation given as an equation of the system: the same
        @test LA.solve(LinearSystem{ZZ,NN}([1 1], [3], [true]); output = :fraction) == r
        # the deprecated alcyon.LinearAlgebra path of MacmahonLifting (concept-placement pass)
        @test alcyon.LinearAlgebra.MacmahonLifting === G.MacmahonLifting
        s = LA.solve(system(A, b); output = :string)
        @test s isa String && occursin("x1", s)
        # `solve` is alcyon.LinearAlgebra.solve, exported by alcyon.LinearAlgebra (2026; by
        # alcyon.Combinatorics before) and alcyon; there is no method on bare matrices
        @test :solve in names(LA) && alcyon.solve === LA.solve
        @test !isdefined(alcyon.Combinatorics, :solve)
        @test !hasmethod(LA.solve, Tuple{Matrix{Int},Vector{Int}})
        @test_throws ArgumentError LA.solve(system(A, b); output = :nothing)
    end

    @testset "end to end: x1 + x2 = n for several n" begin
        for n in 0:4
            r = LA.solve(system([1 1; -1 -1], [n, -n]); output = :fraction)
            @test r == sum(x1^i * x2^(n - i) for i in 0:n) // one(S)
        end
        # x1 + x2 ≤ 2 (one inequality): 6 solutions
        r = LA.solve(system([-1 -1], [-2]); output = :fraction)
        @test r == (1 + x1 + x2 + x1^2 + x1 * x2 + x2^2) // one(S)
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
        gf = LA.solve(system(A, b))                         # the default output
        @test gf isa A_.RationalGeneratingFunction
        sols = brute(A, b, B)
        @test A_.count_lattice_points(gf) == length(sols)
        # the generating function is Σ_solutions x^x: exact values at a point
        pt = [2 // 3, 3 // 5, 5 // 7][1:size(A, 2)]
        @test A_.evaluate(gf, pt) == sum(prod(pt .^ collect(s)) for s in sols)
        # the fraction is the same function
        @test LA.solve(system(A, b); output = :fraction) == A_.to_fraction(gf)
        @test LA.solve(system(A, b); output = :generating_function) == gf
    end
end

@testset "Polyhedral Omega: the :string output (integer ray exponents)" begin
    # Equivalent to the string of İsmail Tapan's implementation, not identical: it printed the
    # (rational) entries of the rays as they were stored, "(1 - (x1^(0//1) * x2^(1//1)))"; alcyon
    # prints integers (review of 2026: the docstrings say so). The numerator exponents were
    # integers there too.
    s = LA.solve(system([1 0; 0 1], [0, 0]); output = :string)
    @test s == "((x1^(0) * x2^(0)))/((1 - (x1^(0) * x2^(1))) * (1 - (x1^(1) * x2^(0))))"
    upstream = "((x1^(0) * x2^(0)))/((1 - (x1^(0//1) * x2^(1//1))) * (1 - (x1^(1//1) * x2^(0//1))))"
    @test replace(upstream, r"(-?\d+)//1\b" => s"\1") == s
    @test LA.solve(system([1 1; -1 -1], [3, -3]); output = :string) ==
          "((x1^(0) * x2^(3)))/((1 - (x1^(0) * x2^(1))) * (1 - (x1^(1) * x2^(-1)))) + " *
          "-(((x1^(4) * x2^(-1)))/((1 - (x1^(1) * x2^(-1))) * (1 - (x1^(1) * x2^(0))))) + " *
          "-(((x1^(0) * x2^(4)))/((1 - (x1^(0) * x2^(1))) * (1 - (x1^(1) * x2^(-1))))) + " *
          "((x1^(5) * x2^(-1)))/((1 - (x1^(1) * x2^(-1))) * (1 - (x1^(1) * x2^(0))))"
end
