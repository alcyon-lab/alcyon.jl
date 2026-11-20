# Tests of packages/Combinatorics/generating_functions.jl and lattice_points.jl (consolidation
# step 4): generating functions of polytopes by Brion's theorem (tangent cones of alcyon's
# PolyhedralCone, POGA's fundamental parallelepipeds), the cube [0,k]^d with (k+1)^d lattice
# points, cross-checked with LattE's .rat files of data/GFPolyhedraArithmetic, and the counting
# by black-box sparse interpolation of GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos).

using Test
using alcyon
const A = alcyon.Algebra
const C = alcyon.Combinatorics
const G = alcyon.Geometry
const CUBES = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "GFPolyhedraArithmetic",
                                "Benchmarks", "instances", "cubes"))

box(ks) = G.Polytope(vec([collect(v) for v in Iterators.product([[0, k] for k in ks]...)]))

@testset "generating functions of polytopes" begin
    @testset "cube [0,k]^d by Brion: (k+1)^d lattice points" for d in 1:3, k in 1:3
        P = box(fill(k, d))
        f = C.generating_function(P)
        @test f isa A.RationalGeneratingFunction
        @test A.nterms(f) == 2^d                       # one term per vertex cone
        @test A.count_lattice_points(f) == (k + 1)^d
        @test C.count_lattice_points(P) == (k + 1)^d
        @test C.count_lattice_points(P; method = :enumeration) == (k + 1)^d
        # the same function as the closed form and as GFPolyhedraArithmetic's hypercube_brion
        @test A.to_fraction(f) == A.to_fraction(C.hypercube_generating_function(fill(k, d)))
        @test A.to_fraction(f) == A.to_fraction(C.hypercube_brion(fill(k, d)))
        @test C.hypercube_brion(fill(k, d)) == f
        # exact values at a point: Σ_{x ∈ [0,k]^d} pt^x
        pt = [2 // 3, 5, -3 // 7][1:d]
        @test A.evaluate(f, pt) == prod(sum(p^i for i in 0:k) for p in pt)
    end

    @testset "box, triangle, and a rational vertex" begin
        @test C.count_lattice_points(box([2, 3])) == 12
        T = G.Polytope([[0, 0], [4, 0], [0, 4]])
        f = C.generating_function(T)
        @test A.count_lattice_points(f) == 15 == C.count_lattice_points(T; method = :enumeration)
        @test Set(C.lattice_points(T)) == Set([[i, j] for i in 0:4 for j in 0:4 if i + j <= 4])
        # a triangle with non-integral vertices: x, y ≥ 0, 2x + 2y ≤ 5 (6 lattice points)
        Q = G.Polytope([-1 0; 0 -1; 2 2], [0, 0, 5])
        @test A.count_lattice_points(C.generating_function(Q)) == 6 == length(C.lattice_points(Q))
        # the lattice points are the monomials of the generating function
        L = C.laurent_polynomial(C.generating_function(T))
        @test A.nterms(L) == 1 && isempty(L.terms[1].denominator)
        @test Set(L.terms[1].exponents) == Set(C.lattice_points(T))
        @test all(==(1), L.terms[1].coefficients)
        # a non-simple vertex (the apex of a square pyramid) is not supported
        pyr = G.Polytope([[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 2, 0], [1, 1, 1]])
        @test_throws ArgumentError C.generating_function(pyr)
    end

    @testset "cube_$d.ine.rat (LattE) agrees with Brion" for d in (2, 3)
        rat = A.RationalGeneratingFunction{Int}  # (type check below)
        latte = C.read_latte_rat(joinpath(CUBES, "cube_$d.ine.rat"))
        @test latte isa rat
        P = C.latte_polytope(joinpath(CUBES, "cube_$d.ine"))     # [-1, 1]^d
        @test Set(G.vertices(P)) == Set(vec([collect(v) for v in Iterators.product(fill([-1, 1], d)...)]))
        brion = C.generating_function(P)
        @test A.count_lattice_points(latte) == 3^d == A.count_lattice_points(brion)
        @test A.to_fraction(latte) == A.to_fraction(brion)
        for pt in ([2 // 7, 3 // 7, 5 // 7][1:d], [-3 // 4, -3 // 5, -3 // 11][1:d])
            @test A.evaluate(latte, pt) == A.evaluate(brion, pt) == prod(x -> inv(x) + 1 + x, pt)
        end
        # GFPolyhedraArithmetic's counting: the number of monomials by Berlekamp–Massey
        @test C.count_monomials(latte) == 3^d
        @test C.count_lattice_points(P; method = :interpolation) == 3^d
        @test C.native_simplify_count(latte) == 3^d
    end

    @testset "cone_sum" begin
        # [0, 2] as the Brion sum of its two vertex cones, with explicit pieces
        pieces = [(apex = [0], rays = reshape([1], 1, 1)), (apex = [2], rays = reshape([-1], 1, 1))]
        f = C.cone_sum(pieces, 1)
        @test A.count_lattice_points(f) == 3
        @test A.evaluate(f, [2]) == 1 + 2 + 4
        @test C.laurent_polynomial(f) == A.RationalGeneratingFunction(Dict([0] => 1, [1] => 1, [2] => 1))
    end
end
