# Tests of Polyhedral Omega with a symbolic right-hand side (src/Combinatorics/polyhedral_omega.jl):
# solve(::LinearSystem{SymbolicZZ,NN}, values; output), and the parametric elimination of
# alcyon.Geometry (src/Geometry/cones.jl: parametric_eliminate_coordinates,
# substitute_combination). For every assignment the result must be the generating function of
# the numeric solve(::LinearSystem{ZZ,NN}) with these values, for values of both signs (the
# guards). Written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon

const C = alcyon.Combinatorics
const G = alcyon.Geometry
const V = alcyon.Symbolic.Value
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN, SymbolicZZ

# the parametric solve at `subs` equals the numeric solve of the system with the values `b`
numeric(A, b, e) = C.solve(LinearSystem{ZZ,NN}(A, b, e); output = :fraction)
parametric(S, subs) = C.solve(S, [subs]; output = :fraction)[1]

@testset "Polyhedral Omega with a symbolic right-hand side" begin
    @testset "x1 + x2 = t" begin
        S = LinearSystem{SymbolicZZ,NN}([1 1], [:t], [true])
        gfs = C.solve(S, [Dict(:t => t) for t in -2:4])
        @test length(gfs) == 7 && all(g -> g isa alcyon.Algebra.RationalGeneratingFunction, gfs)
        @test G.count_lattice_points.(gfs) == [0, 0, 1, 2, 3, 4, 5]
        for t in -2:4
            @test parametric(S, Dict(:t => t)) == numeric([1 1], [t], [true])
        end
        # the elimination is done once: the guarded cones, then evaluated per assignment
        cones, fpps = C.solve(S, [Dict(:t => 0), Dict(:t => 3)]; output = :cones)
        @test cones isa G.ParametricCombinationOfCones{V}
        @test length(fpps) == 2 && all(f -> f isa Dict, fpps)
        @test all(((g, _, _),) -> all(e -> e.first.free == Set([:t]), g), cones.cones)
        @test isempty(G.substitute_combination(cones, Dict(:t => -1)))
        to_fraction = alcyon.Algebra.to_fraction
        @test to_fraction(G.generating_function(G.substitute_combination(cones, Dict(:t => 3)); nvars = 2)) ==
              numeric([1 1], [3], [true])
        @test alcyon.Symbolic.substitute(cones, Dict(:t => 3)) isa G.CombinationOfCones
        @test occursin("t ≥ 0", sprint(show, cones))
    end

    @testset "two parameters: x1 + 2 x2 ≥ s, x1 + x2 ≤ u" begin
        A = [1 2; -1 -1]
        S = LinearSystem{SymbolicZZ,NN}(A, [:s, :(-u)])
        for s in -2:3, u in -1:3
            @test parametric(S, Dict(:s => s, :u => u)) == numeric(A, [s, -u], [false, false])
        end
        # one assignment at a time or all at once: the same
        vals = [Dict(:s => s, :u => 2) for s in -1:2]
        @test C.solve(S, vals; output = :fraction) == [parametric(S, v) for v in vals]
    end

    @testset "an expression, numbers and Values in b" begin
        A = [2 3; 1 -1]
        S = LinearSystem{SymbolicZZ,NN}(A, Any[:(2k - 1), 0], [true, false])
        for k in -1:4
            @test parametric(S, Dict(:k => k)) == numeric(A, [2k - 1, 0], [true, false])
        end
        S2 = LinearSystem{SymbolicZZ,NN}(A, [V(:(2k - 1)), V(0)], [true, false])
        @test parametric(S2, Dict(:k => 3)) == numeric(A, [5, 0], [true, false])
        # no symbols at all: the numeric result
        S3 = LinearSystem{SymbolicZZ,NN}([1 1], [3], [true])
        @test parametric(S3, Dict{Symbol,Int}()) == numeric([1 1], [3], [true])
    end

    @testset "three variables, three parameters" begin
        A = [1 1 1; 1 -1 0; 0 1 2]
        e = [true, false, false]
        S = LinearSystem{SymbolicZZ,NN}(A, [:p, :q, :r], e)
        for p in 0:3, q in -2:1, r in -1:2
            @test parametric(S, Dict(:p => p, :q => q, :r => r)) == numeric(A, [p, q, r], e)
        end
    end

    @testset "the output forms" begin
        S = LinearSystem{SymbolicZZ,NN}([1 1], [:t], [true])
        subs = [Dict(:t => 2)]
        gf = C.solve(S, subs)[1]
        @test gf isa alcyon.Algebra.RationalGeneratingFunction
        @test alcyon.Algebra.to_fraction(gf) == numeric([1 1], [2], [true])
        @test C.solve(S, subs; output = :string)[1] isa String
        f = C.solve(S, subs; output = :symbolics)[1]
        # x1^2 + x1 x2 + x2^2 at (2, 3)
        Symbolics = alcyon.Geometry.Symbolics
        @test f isa alcyon.Algebra.CallableRationalFunction
        @test Symbolics.value(Symbolics.simplify(f(2, 3))) == 4 + 6 + 9
        @test C.solve(S, Dict{Symbol,Int}[]) == []
        @test_throws ArgumentError C.solve(S, subs; output = :nothing)
    end

    @testset "errors" begin
        # symbols only in b
        @test_throws ArgumentError C.solve(LinearSystem{SymbolicZZ,NN}(Any[:a 1], [:t]), [Dict(:t => 1, :a => 1)])
        @test_throws ArgumentError C.solve(LinearSystem{SymbolicZZ,NN}([1 1], [1 // 2]), [Dict{Symbol,Int}()])
        # a value for every parameter
        S = LinearSystem{SymbolicZZ,NN}([1 2; -1 -1], [:s, :(-u)])
        @test_throws ArgumentError C.solve(S, [Dict(:s => 1)])
        # Symbolics.jl Nums are not supported
        x = alcyon.Geometry.Symbolics.variable(:x)
        @test_throws ArgumentError C.solve(LinearSystem{SymbolicZZ,NN}([1 1], [x]), [Dict(:x => 1)])
        # LinearSystem{ZZ,NN} has no method with values
        @test_throws MethodError C.solve(LinearSystem{ZZ,NN}([1 1], [3]), [Dict(:t => 1)])
    end
end
