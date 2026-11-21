# Tests of packages/Geometry/lattice_points.jl and the tangent cones of polytopes.jl
# (consolidation step 4): generating functions of polytopes by Brion's theorem (tangent cones of
# alcyon's PolyhedralCone, POGA's fundamental parallelepipeds), the cube [0,k]^d with (k+1)^d
# lattice points, and the counting by black-box sparse interpolation of GFPolyhedraArithmetic
# (Betsani, Zafeirakis Zafeirakopoulos). Until the concept-placement pass (2026) this was
# packages/Combinatorics/test/generating_functions.jl (moved with git mv); its LattE testset is
# in Combinatorics/test/latte.jl, its cone_sum testset in Combinatorics/test/generating_functions.jl.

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
        f = G.generating_function(P)
        @test f isa A.RationalGeneratingFunction
        @test A.nterms(f) == 2^d                       # one term per vertex cone
        @test G.count_lattice_points(f) == (k + 1)^d
        @test G.count_lattice_points(P) == (k + 1)^d
        @test G.count_lattice_points(P; method = :enumeration) == (k + 1)^d
        # the same function as the closed form and as GFPolyhedraArithmetic's hypercube_brion
        @test A.to_fraction(f) == A.to_fraction(G.hypercube_generating_function(fill(k, d)))
        @test A.to_fraction(f) == A.to_fraction(G.hypercube_brion(fill(k, d)))
        @test G.hypercube_brion(fill(k, d)) == f
        # exact values at a point: Σ_{x ∈ [0,k]^d} pt^x
        pt = [2 // 3, 5, -3 // 7][1:d]
        @test A.evaluate(f, pt) == prod(sum(p^i for i in 0:k) for p in pt)
    end

    @testset "box, triangle, and a rational vertex" begin
        @test G.count_lattice_points(box([2, 3])) == 12
        T = G.Polytope([[0, 0], [4, 0], [0, 4]])
        f = G.generating_function(T)
        @test G.count_lattice_points(f) == 15 == G.count_lattice_points(T; method = :enumeration)
        @test Set(G.lattice_points(T)) == Set([[i, j] for i in 0:4 for j in 0:4 if i + j <= 4])
        # a triangle with non-integral vertices: x, y ≥ 0, 2x + 2y ≤ 5 (6 lattice points)
        Q = G.Polytope([-1 0; 0 -1; 2 2], [0, 0, 5])
        @test G.count_lattice_points(G.generating_function(Q)) == 6 == length(G.lattice_points(Q))
        # the lattice points are the monomials of the generating function
        L = A.laurent_polynomial(G.generating_function(T))
        @test A.nterms(L) == 1 && isempty(L.terms[1].denominator)
        @test Set(L.terms[1].exponents) == Set(G.lattice_points(T))
        @test all(==(1), L.terms[1].coefficients)
        # a non-simple vertex (the apex of a square pyramid) is not supported
        pyr = G.Polytope([[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 2, 0], [1, 1, 1]])
        @test_throws ArgumentError G.generating_function(pyr)
    end

    # the former alcyon.Combinatorics paths (concept-placement pass): the same functions
    @testset "re-exported by alcyon.Combinatorics" begin
        for name in (:generating_function, :tangent_cones, :lattice_points, :count_lattice_points,
                     :hypercube_generating_function, :hypercube_brion)
            @test getfield(C, name) === getfield(G, name)
        end
        @test C.count_monomials === A.count_monomials && C.laurent_polynomial === A.laurent_polynomial
        @test C.native_simplify_count === A.native_simplify_count
        # tangent cones of the square [0,2]^2: four simplicial cones at its vertices
        cs = G.tangent_cones(box([2, 2]))
        @test length(cs) == 4 && all(G.issimplicial, cs)
        @test Set(c.apex for c in cs) == Set([[0, 0], [2, 0], [0, 2], [2, 2]])
    end
end
