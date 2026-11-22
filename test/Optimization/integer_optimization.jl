# Tests of the integer optimization of alcyon.Optimization (src/Optimization/integer_optimization.jl):
# solve(::LinearSystem{ZZ,NN}, f, values; output), Polyhedral Omega with an objective row.
# 2026: moved here from test/Combinatorics/polyhedral_omega.jl and
# polyhedral_omega_symbolics.jl (the testsets with an objective, which called the removed
# function PolyhedralOmega(A, b, f, values) and polyhedral_omega(A, b, f, values); the checks are
# the same).
# Authors of the tested code: İsmail Tapan (his Polyhedral Omega implementation,
# github.com/ismltpn/POGA, and its Symbolics.jl version) and Zafeirakis Zafeirakopoulos
# (consolidation); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const AbstractAlgebra = alcyon.Algebra.AbstractAlgebra   # (not in the test environment)
const Symbolics = alcyon.Geometry.Symbolics               # (not in the test environment)

const O = alcyon.Optimization
const G = alcyon.Geometry
const A_ = alcyon.Algebra
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN

system(A, b) = LinearSystem{ZZ,NN}(A, b)
ring(n) = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$(i)" for i in 1:n])

# x1 + x2 = 3 (two inequalities), x ≥ 0: the 4 solutions (3,0), (2,1), (1,2), (0,3)
const A = [1 1; -1 -1]
const b = [3, -3]
const sols = [(3, 0), (2, 1), (1, 2), (0, 3)]

@testset "integer optimization: solve(S, f, values)" begin
    @testset "the method" begin
        @test O.solve === alcyon.LinearAlgebra.solve === alcyon.Combinatorics.solve
        @test :solve in names(O)
        @test_throws DimensionMismatch O.solve(system(A, b), [1, 2, 3], [0])
        @test_throws ArgumentError O.solve(system(A, b), [1, 2], [0]; output = :nothing)
    end

    @testset "end to end with an objective: symbolic apex substituted" begin
        # objective f = (1, 2): the third variable marks f·x + α, here for α = 0 and α = 1
        rs = O.solve(system(A, b), [1, 2], [0, 1]; output = :fraction)
        T, (y1, y2, y3) = ring(3)
        for (k, α) in enumerate([0, 1])
            @test rs[k] == sum(y1^a * y2^c * y3^(a + 2c + α) for (a, c) in sols) // one(T)
        end
        # the eliminated cones still carry the symbol α in their apex
        cones, fpps = O.solve(system(A, b), [1, 2], [0, 1]; output = :cones)
        @test any(c -> any(v -> v isa alcyon.Symbolic.Value && !isempty(v.free), c.apex),
                  first.(cones.cones))
        @test length(fpps) == 2 && all(d -> d isa Dict, fpps)
        # the equation given as an equation of the system: the same
        @test O.solve(LinearSystem{ZZ,NN}([1 1], [3], [true]), [1, 2], [0, 1]; output = :fraction) == rs
    end

    @testset "RationalGeneratingFunction output (consolidation step 4)" begin
        # the generating functions for each value of α (the default output)
        rs = O.solve(system(A, b), [1, 2], [0, 1])
        @test length(rs) == 2 && all(r -> r isa A_.RationalGeneratingFunction, rs)
        @test A_.count_lattice_points(rs[1]) == 4
        @test A_.to_fraction(rs[2]) == O.solve(system(A, b), [1, 2], [0, 1]; output = :fraction)[2]
        # the level sets of f·x: at x1 = x2 = 1, x3 = 2 the sum of 2^(f·x) over the solutions
        @test A_.evaluate(rs[1], [1, 1, 2]) == sum(2^(a + 2c) for (a, c) in sols)
        @test O.solve(system(A, b), [1, 2], [0]; output = :string)[1] isa String
    end

    @testset "Symbolics.jl output (merged in the concept-placement pass)" begin
        # with an objective: Symbolics expressions (the output of the Symbolics.jl version of
        # the Polyhedral Omega implementation); their values agree with the generating functions
        es = O.solve(system(A, b), [1, 2], [0, 1]; output = :symbolics)
        gs = O.solve(system(A, b), [1, 2], [0, 1]; output = :generating_function)
        es2 = O.solve(system(A, b), [1, 2], [0, 1]; output = :symbolics)
        @test length(es) == 2 && isequal(es, es2)
        x = Symbolics.get_variables(es[1])
        pt = Dict(v => 1 // (i + 1) for (i, v) in enumerate(sort(x; by = string)))
        @test Symbolics.value(Symbolics.substitute(es[1], pt)) ==
              A_.evaluate(gs[1], [pt[v] for v in sort(x; by = string)])
    end
end
