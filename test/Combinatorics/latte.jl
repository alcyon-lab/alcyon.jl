# Tests of src/Combinatorics/latte.jl (consolidation step 4): the one LattE `.rat` parser,
# merged from GFPolyhedraArithmetic's RatParser.jl (coefficient 1) and BoT.jl (signed
# coefficients), producing alcyon.Algebra.RationalGeneratingFunction; LattE H-representations.
# Authors of the tested code: Betsani and Zafeirakis Zafeirakopoulos (GFPolyhedraArithmetic);
# tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const A = alcyon.Algebra
const C = alcyon.Combinatorics
const G = alcyon.Geometry
const DATA = normpath(joinpath(@__DIR__, "..", "..", "data", "GFPolyhedraArithmetic"))

@testset "LattE .rat parser" begin
    @testset "signed coefficients: knapsackbaby1.equ.rat" begin
        # x1 + 2 x2 + 3 x3 = 6, x ≥ 0 (knapsackbaby1.equ): 7 solutions; LattE's Barvinok
        # decomposition writes a term with the coefficient (-1)
        path = joinpath(DATA, "Code", "becnhmarks", "instances", "knapsackbaby1.equ.rat")
        f = C.read_latte_rat(path)
        @test A.nvars(f) == 3
        @test any(t -> any(<(0), t.coefficients), f.terms)
        # the two terms with the same denominator are merged: (x2^3 - x3^2)/(...)
        @test A.nterms(f) == 4
        @test A.count_lattice_points(f) == 7
        sols = [[a, b, c] for a in 0:6 for b in 0:3 for c in 0:2 if a + 2b + 3c == 6]
        @test length(sols) == 7
        pt = [2 // 3, 3 // 5, 5 // 7]
        @test A.evaluate(f, pt) == sum(prod(pt .^ s) for s in sols)
        @test C.laurent_polynomial(f) == A.RationalGeneratingFunction(Dict(s => 1 for s in sols))
    end

    @testset "parse_latte_rat" begin
        f = C.parse_latte_rat("(-2)*x[0]^2*x[1]^(-1)/((1-x[0])) + 3/((1-x[1]^(-1))*(1-x[0])) + x[1]")
        @test A.nvars(f) == 2 && eltype(f) == Int
        @test A.nterms(f) == 3
        @test f.terms[1].coefficients == [-2] && f.terms[1].exponents == [[2, -1]]
        @test f.terms[2].coefficients == [3] && f.terms[2].denominator == [[0, -1], [1, 0]]
        @test isempty(f.terms[3].denominator)
        g = C.parse_latte_rat("-x[0]/((1-x[0])) + (1/2)*x[0]^3/((1-x[0]))")
        @test eltype(g) == Rational{BigInt}
        @test g.terms[1].coefficients == [-1, 1 // 2]
        @test iszero(C.parse_latte_rat("0"))
        @test C.parse_latte_rat("x[0]/((1-x[0])) + (-1)*x[0]/((1-x[0]))") |> iszero
        @test_throws ErrorException C.parse_latte_rat("x[0]/((2-x[0]))")
        @test_throws ErrorException C.parse_latte_rat("y[0]")
    end

    @testset "round trip: write_latte_rat / read_latte_rat" begin
        for path in (joinpath(DATA, "Benchmarks", "instances", "cubes", "cube_3.ine.rat"),
                     joinpath(DATA, "Code", "becnhmarks", "instances", "knapsackbaby1.equ.rat"),
                     joinpath(DATA, "Benchmarks", "example1.rat"))
            f = C.read_latte_rat(path)
            io = IOBuffer()
            C.write_latte_rat(io, f)
            @test C.read_latte_rat(IOBuffer(String(take!(io)))) == f
        end
        f = C.parse_latte_rat("(-3)*x[0]^2/((1-x[0]^(-1))*(1-x[1])) + (1/2)*x[1]")
        @test C.parse_latte_rat(C.latte_string(f)) == f
        mktempdir() do dir
            p = joinpath(dir, "f.rat")
            C.write_latte_rat(p, f)
            @test C.read_latte_rat(p) == f
        end
    end

    @testset "H-representations" begin
        n, rows, lin, nonneg = C.read_latte_hrep(joinpath(DATA, "Benchmarks", "instances", "yoshida", "knapsackbaby1.equ"))
        @test n == 3 && rows[1] == [6, -1, -2, -3] && lin == Set([1])
        P = C.latte_polytope(joinpath(DATA, "Benchmarks", "instances", "yoshida", "knapsackbaby1.equ"))
        @test length(C.lattice_points(P)) == 7
        bb = C.load_rat_blackbox(joinpath(DATA, "Benchmarks", "instances", "cubes", "cube_2.ine.rat"))
        @test bb.nvars == 2 && bb.honest([2, 3]) == (1 // 2 + 1 + 2) * (1 // 3 + 1 + 3)
    end
end

# from test/Combinatorics/generating_functions.jl (concept-placement pass: Brion is in
# alcyon.Geometry, this testset compares it with LattE's files)
@testset "LattE and Brion" begin
    CUBES = joinpath(DATA, "Benchmarks", "instances", "cubes")
    @testset "cube_$d.ine.rat (LattE) agrees with Brion" for d in (2, 3)
        rat = A.RationalGeneratingFunction{Int}  # (type check below)
        latte = C.read_latte_rat(joinpath(CUBES, "cube_$d.ine.rat"))
        @test latte isa rat
        P = C.latte_polytope(joinpath(CUBES, "cube_$d.ine"))     # [-1, 1]^d
        @test Set(G.vertices(P)) == Set(vec([collect(v) for v in Iterators.product(fill([-1, 1], d)...)]))
        brion = G.generating_function(P)
        @test A.count_lattice_points(latte) == 3^d == G.count_lattice_points(brion)
        @test A.to_fraction(latte) == A.to_fraction(brion)
        for pt in ([2 // 7, 3 // 7, 5 // 7][1:d], [-3 // 4, -3 // 5, -3 // 11][1:d])
            @test A.evaluate(latte, pt) == A.evaluate(brion, pt) == prod(x -> inv(x) + 1 + x, pt)
        end
        # GFPolyhedraArithmetic's counting: the number of monomials by Berlekamp–Massey
        @test C.count_monomials(latte) == 3^d
        @test G.count_lattice_points(P; method = :interpolation) == 3^d
        @test C.native_simplify_count(latte) == 3^d
    end
end

# from test/Algebra/rational_functions.jl (concept-placement pass: latte_string, the
# writer of the `.rat` syntax, moved from alcyon.Algebra to latte.jl)
@testset "latte_string" begin
    RGF, RT = A.RationalGeneratingFunction, A.RationalTerm
    f = RGF([RT([[0, 0], [1, 1]], [1, 1], [[1, 0], [1, 2]])])     # (1 + x1 x2)/((1 - x1)(1 - x1 x2^2))
    @test C.latte_string(f) == "(1+x[0]*x[1])/((1-x[0])*(1-x[0]*x[1]^2))"
    @test C.latte_string(RGF([RT(-2, [1, -1], [[0, 1]])])) == "(-2)*x[0]*x[1]^(-1)/((1-x[1]))"
    # round trips: string -> parser -> the same function
    g = 3 * f - RGF([RT(1, [-1, 2], [[0, -1]])])
    @test C.parse_latte_rat(C.latte_string(g)) == g
    @test A.to_fraction(C.parse_latte_rat(C.latte_string(g))) == A.to_fraction(g)
end
