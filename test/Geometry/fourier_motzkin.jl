# Tests of Fourier–Motzkin elimination (src/Geometry/fourier_motzkin.jl): fourier_motzkin
# (projection) and fourier_motzkin_feasible, with strict and non-strict rows, exact over the
# rationals; and consistent_guards (src/Geometry/cones.jl), the guards of the parametric
# elimination as a linear system. Written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const G = alcyon.Geometry

@testset "Fourier–Motzkin" begin
    @testset "projection" begin
        # x ≥ y, y ≥ 1, x < 3: eliminating y leaves 1 ≤ x < 3
        A, b, s = G.fourier_motzkin([1 -1; 0 1; -1 0], [0, 1, -3]; strict = [false, false, true], eliminate = [2])
        @test size(A, 2) == 1
        rows = Set(zip(A[:, 1], b, s))
        @test rows == Set([(1, 1, false), (-1, -3, true)])
        # the projection agrees with the original system on a grid of points
        A3 = [1 1 0; 1 -1 1; 0 -1 -1; -1 0 2]
        b3 = [0, -2, -3, -4]
        st = [false, true, false, false]
        P, q, ps = G.fourier_motzkin(A3, b3; strict = st, eliminate = [3])
        holds(A, b, s, x) = all(i -> s[i] ? A[i, :]' * x > b[i] : A[i, :]' * x >= b[i], axes(A, 1))
        for x in -4:4, y in -4:4
            ext = any(z -> holds(A3, b3, st, [x, y, z]), -40//1:1//4:40)
            @test holds(P, q, ps, [x, y]) == ext
        end
        # eliminating everything: a system without variables
        A0, b0, s0 = G.fourier_motzkin([1; -1;;], [0, -1])
        @test size(A0, 2) == 0
        @test_throws DimensionMismatch G.fourier_motzkin([1 2], [1, 2])
    end

    @testset "feasibility" begin
        F = G.fourier_motzkin_feasible
        @test F([1 0; 0 1; -1 -1], [0, 0, 0]; strict = [false, false, true]) == false   # x, y ≥ 0, x + y < 0
        @test F([1 0; 0 1; -1 -1], [0, 0, 0]) == true                                  # x = y = 0
        @test F([1; -1;;], [1, -1]) == true                                            # x = 1
        @test F([1; -1;;], [1, -1]; strict = [true, false]) == false                   # x > 1, x ≤ 1
        @test F([2 -1; -1 2; -1 -1], [0, 0, -1 // 2]) == true
        @test F(zeros(Int, 1, 0), [1]) == false && F(zeros(Int, 1, 0), [0]) == true
        @test F(zeros(Int, 1, 0), [0]; strict = [true]) == false
        @test F(zeros(Int, 0, 2), Int[]) == true
        # the cap: undecided
        n = 6
        A = vcat([j == i ? 1 : 0 for i in 1:n, j in 1:n], [j == i ? -1 : (j == i % n + 1 ? 1 : 0) for i in 1:n, j in 1:n])
        @test F(A, zeros(Int, 2n); maxrows = 3) === nothing
        @test F(A, zeros(Int, 2n)) == true
    end

    @testset "consistent_guards" begin
        cg = G.consistent_guards
        t, s = alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(:t), alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(:s)
        @test cg(Pair{alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ},Bool}[])
        @test !cg([t => true, t => false])                          # t ≥ 0, t < 0
        @test cg([t => true, -t => true])                           # t = 0
        @test !cg([(t - 1) => true, (t - 1 // 2) => false])         # t ≥ 1, t < 1/2
        @test !cg([(s + t) => false, s => true, t => true])
        @test !cg([(s - 2t) => true, (t - 1) => true, (s - 1) => false])   # s ≥ 2t ≥ 2 > s
        @test cg([(s - 2t) => true, (t - 1) => true, (s - 3) => true])
        @test !cg([alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(-1) => true]) && !cg([alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(0) => false]) && cg([alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(0) => true])
        @test cg([alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}(:(t * t)) => false])                            # not affine: undecided
    end
end
