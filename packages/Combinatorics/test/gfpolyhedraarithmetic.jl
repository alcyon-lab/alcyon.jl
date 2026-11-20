# Tests for alcyon.Geometry.GFPolyhedraArithmetic: arithmetic of generating functions of
# polyhedra, by Betsani and Zafeirakis Zafeirakopoulos,
# https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic.
# Upstream has no tests; these were written for the alcyon integration.
# Consolidation step 4: moved from packages/Geometry/GFPolyhedraArithmetic/test/runtests.jl
# (git mv); alcyon.Geometry.GFPolyhedraArithmetic is now a deprecated alias module (the code is
# in alcyon.Combinatorics (latte.jl) and alcyon.Algebra.Polynomials (sparse_interpolation.jl,
# sparse_determinants.jl)); `parse_rat` returns a RationalGeneratingFunction (`nvars(rf)` for
# `rf.nvars`); the MatrixBOT bugs are fixed.
#
# Run with the whole alcyon test suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#
#  * Berlekamp-Massey and Hankel determinant/rank monomial counting (Code/Functions.jl) and
#    Ben-Or-Tiwari sparse interpolation on a polynomial with known support and coefficients;
#  * RatParser (Benchmarks/RatParser.jl, now latte.jl) on LattE generating functions of cubes from
#    data/GFPolyhedraArithmetic: the generating function of [-1,1]^d is prod_j (1/x_j + 1 + x_j),
#    i.e. it has (k+1)^d = 3^d lattice points (k = 2, the side length);
#  * Code/MatrixBOT.jl (submodule MatrixBOT): its bugs (recorded as @test_broken) are fixed in
#    consolidation step 4.

using Test
using alcyon

const G = alcyon.Geometry.GFPolyhedraArithmetic
const Nemo = G.Nemo
const CUBES = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "GFPolyhedraArithmetic",
                                "Benchmarks", "instances", "cubes"))

# f = 3 x^2 y + 5 y^3 + 7: 3 monomials. The black boxes are evaluated at powers of the
# primes (2, 3), so the monomials x^a y^b correspond to the roots 2^a 3^b = 12, 27, 1.
f(pt) = 3 * pt[1]^2 * pt[2] + 5 * pt[2]^3 + 7
const ROOTS = Set([12, 27, 1])

@testset "GFPolyhedraArithmetic" begin

    @testset "Berlekamp-Massey monomial count ($fn)" for fn in (
            :number_of_monomials_bm_list, :number_of_monomials_bm_list2, :number_of_monomials_bm_pol,
            :number_of_monomials_bm_pol2, :number_of_monomials_bm_pol3, :number_of_monomials_bm_pol4)
        t, L = getfield(G, fn)(f, 2, 2)
        @test t == 3
        # minimal polynomial of the sequence f(2^i, 3^i): (z - 12)(z - 27)(z - 1)
        if L isa AbstractVector
            @test L == Nemo.QQ.([1, -40, 363, -324])
        else
            @test Set(Nemo.roots(L)) == Set(Nemo.QQ.(collect(ROOTS)))
        end
    end

    @testset "Hankel determinant / rank monomial count ($fn)" for fn in (
            :number_of_monomials_det, :number_of_monomials_det2,
            :number_of_monomials_rank, :number_of_monomials_rank2)
        t, vals = redirect_stdout(devnull) do
            getfield(G, fn)(f, 2, 2, 2)
        end
        @test t == 3
        @test vals == [f([big(2)^i, big(3)^i]) for i in 1:6]
    end

    @testset "Ben-Or-Tiwari: recover monomials and coefficients" begin
        t, vals, _ = G.number_of_monomials_det(f, 2, 2, 2)
        exps, is_poly, mis = G.generating_monomials(vals, nothing, BigInt[2, 3])
        @test is_poly
        @test Set(mis) == Set(Nemo.QQ.(collect(ROOTS)))
        coeffs = G.generating_coefficients(mis, vals)
        terms = Dict(Tuple(exps[i, :]) => coeffs[i] for i in 1:t)
        @test terms == Dict((2, 1) => 3, (0, 3) => 5, (0, 0) => 7)
    end

    @testset "RatParser: cube_$d.ine.rat" for d in (2, 3)
        path = joinpath(CUBES, "cube_$d.ine.rat")
        rf = G.parse_rat(path)
        @test G.nvars(rf) == d                  # was rf.nvars (consolidation step 4)
        @test rf isa G.RatFunction && rf isa alcyon.Algebra.RationalGeneratingFunction
        # the .ine file is [-1,1]^d: every vertex cone contributes one term
        @test length(rf.terms) == 2^d
        bb = G.load_rat_blackbox(path)
        @test bb.nvars == d
        for pt in ([Nemo.QQ(p, 7) for p in (2, 3, 5)[1:d]], [Nemo.QQ(-3, q) for q in (4, 5, 11)[1:d]])
            # sum over the lattice points {-1,0,1}^d of x^p
            @test bb.honest(pt) == prod(x -> inv(x) + 1 + x, pt)
        end
        # number of monomials of the simplified generating function = lattice points = 3^d
        @test G.number_of_monomials_bm_list(bb.honest, bb.nvars, 4)[1] == 3^d
        @test G.number_of_monomials_bm_pol4(bb.honest, bb.nvars, 4)[1] == 3^d
    end

    @testset "RatParser helpers" begin
        @test G.split_depth0("a+(b+c)+d", '+') == ["a", "(b+c)", "d"]
        @test G.strip_outer_parens("(a+b)") == "a+b"
        @test G.strip_outer_parens("(a)*(b)") == "(a)*(b)"
        @test G.parse_monomial("x[0]^(-2)*x[2]", 3) == [-2, 0, 1]
        @test G.parse_monomial("1", 2) == [0, 0]
    end

    @testset "MatrixBOT (Code/MatrixBOT.jl)" begin
        M = G.MatrixBOT
        R, (x, y) = Nemo.polynomial_ring(Nemo.QQ, [:x, :y])
        p = 3x^2 * y + 5y^3 + 7
        bb = [(q, vars, vals) -> Nemo.evaluate(q, vals), p]
        # benortiwari used `AbstractAlgebra.ZZ`, but AbstractAlgebra was not imported
        # (UndefVarError); it also read the factorizations at the wrong index.
        @test (try redirect_stdout(() -> M.benortiwari(bb, [x, y], 3) == p, devnull) catch; false end)   # fixed in consolidation step 4
        # find_det -> SymDet built `matrix(Nemo.QQ, m, m, Mat)` from a matrix of polynomials,
        # which cannot be converted to QQ; and MatrixBOT.generating_monomials used `nvars`
        # before defining it. The determinant of [x 1; 0 y] is x*y.
        @test (try redirect_stdout(() -> M.find_det([x 1; 0 y], R)[2] == [1], devnull) catch; false end)   # fixed in consolidation step 4
        (exps, _), _ = M.find_det([x 1; 0 y], R)
        @test exps == [1 1]
        # a 3x3 determinant with several monomials
        D = [x y 0; 1 x y; 0 1 x]
        @test M.sparse_determinant(D, R) == Nemo.det(Nemo.matrix(R, D)) == x^3 - 2x * y
        # the old names of the submodule
        @test M.number_of_monomials_rank([M.SymDet, [x 1; 0 y]], [x, y], 1, 4)[1] == 1
    end
end
