# Tests of integer optimization with a symbolic right-hand side (src/Optimization/integer_optimization.jl):
# solve(::LinearSystem{Symbolic{ZZ},NN}, f, values; shift, output), compared with the numeric
# solve(::LinearSystem{ZZ,NN}, f, values) for values of the parameters of both signs and
# several shifts. Written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const O = alcyon.Optimization
const G = alcyon.Geometry
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN
using alcyon.Arithmetic: Symbolic   # the coefficient domain Symbolic{ZZ}

numeric(A, b, e, f, v) = O.solve(LinearSystem{ZZ,NN}(A, b, e), f, [v]; output = :fraction)[1]
parametric(S, f, subs) = O.solve(S, f, [subs]; output = :fraction)[1]

@testset "integer optimization with a symbolic right-hand side" begin
    @testset "x1 + x2 = t, f = (1, 2)" begin
        S = LinearSystem{Symbolic{ZZ},NN}([1 1], [:t], [true])
        for t in -2:4, α in (0, 1, -2)
            @test parametric(S, [1, 2], Dict(:t => t, :α => α)) == numeric([1 1], [t], [true], [1, 2], α)
        end
        # the shift defaults to 0; one elimination for all the assignments
        rs = O.solve(S, [1, 2], [Dict(:t => 3), Dict(:t => 3, :α => 1)]; output = :fraction)
        @test rs == [numeric([1 1], [3], [true], [1, 2], 0), numeric([1 1], [3], [true], [1, 2], 1)]
        F = O.solve(S, [1, 2], [Dict(:t => 3)])[1]
        @test F isa alcyon.Algebra.RationalGeneratingFunction
        @test alcyon.Algebra.evaluate(F, [1, 1, 2]) == 2^3 + 2^4 + 2^5 + 2^6
        cones, fpps = O.solve(S, [1, 2], [Dict(:t => 3)]; output = :cones)
        @test cones isa G.ParametricCombinationOfCones && length(fpps) == 1
        @test O.solve(S, [1, 2], [Dict(:t => 2)]; output = :string)[1] isa String
        # another name for the shift
        @test parametric(S, [1, 2], Dict(:t => 2, :β => 1)) == numeric([1 1], [2], [true], [1, 2], 0)
        @test O.solve(S, [1, 2], [Dict(:t => 2, :β => 1)]; shift = :β, output = :fraction)[1] ==
              numeric([1 1], [2], [true], [1, 2], 1)
    end

    @testset "two parameters" begin
        A = [1 2; -1 -1]
        S = LinearSystem{Symbolic{ZZ},NN}(A, [:s, :(-u)])
        for s in -1:3, u in -1:2
            @test parametric(S, [3, -1], Dict(:s => s, :u => u, :α => 2)) ==
                  numeric(A, [s, -u], falses(2), [3, -1], 2)
        end
    end

    @testset "errors" begin
        S = LinearSystem{Symbolic{ZZ},NN}([1 1], [:t], [true])
        @test_throws DimensionMismatch O.solve(S, [1, 2, 3], [Dict(:t => 1)])
        @test_throws ArgumentError O.solve(S, [1, 2], [Dict(:α => 1)])          # no value for t
        @test_throws ArgumentError O.solve(S, [1, 2], [Dict(:t => 1)]; shift = :t)
        @test_throws ArgumentError O.solve(S, [1, 2], [Dict(:t => 1)]; output = :nothing)
    end
end
