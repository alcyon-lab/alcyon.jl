# Tests of the alternative methods of the Minkowski decomposition and of the chamber complex,
# XLVII-47's algorithms (alcyon-lab branch minkDecomp), packages/Geometry/minkowski_alternatives.jl:
# minkowski_decomposition(P; method = :normal_fan / :chamber), chamber_complex(A; method = :subsets).
# This file was XLVII-47's test/minkdecomp/runtests.jl (packages/Geometry/alternatives/test/
# runtests.jl from consolidation step 3, moved here with git mv when the code was ported off Oscar
# into alcyon.Geometry, clean-up of 2026). Until then the code was not loaded by alcyon and the
# file ran in its own environment, with 5 @test_broken: Base.issubset on two Polyhedra.jl
# polyhedra (ambiguous with Polyhedra's own method), `last` (the same), ChamberComplex(A) (removed
# AbstractAlgebra API), ChamberComplex of a rank-deficient A (`printf`), and the Oscar part. They
# are real tests now. The cross-checks compare every method with the default one on the test
# polytopes of minkowski_decomposition.jl (except the 10-dimensional one: see
# packages/Geometry/benchmarks/minkowski_methods.jl for it and for larger chamber complexes).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon
using Polyhedra
import CDDLib

const G = alcyon.Geometry
const lib = CDDLib.Library(:exact)

raydirs(p) = sort([Vector{Rational{BigInt}}(Polyhedra.coord(r)) for r in Polyhedra.rays(p)])
# a summand up to translation: its vertices, moved so that the smallest one is at the origin
canon(S) = (V = G.vertices(S); m = minimum(V); sort([v - m for v in V]))

@testset "XLVII-47's alternatives (minkowski_alternatives.jl)" begin

    @testset "helpers of ChamberComplex.jl" begin
        @testset "basis cones (find_Is)" begin
            # C_S = span(columns of A) + cone(e_i : i ∉ S)
            A = [1 0; 0 1; 1 1]
            C = G._xlvii_basis_cone(A, [1, 2], lib)
            @test Polyhedra.dim(C) == 3
            @test G._xlvii_in([1, 1, 2], C) && G._xlvii_in([0, 0, 5], C)   # tight at (1,1), slack in row 3
            @test !G._xlvii_in([0, 0, -1], C)                             # x = 0, y = 0, x + y ≤ -1: no
            @test length(collect(Polyhedra.lines(C))) == 2
        end

        @testset "CheckR" begin
            A = [1 0; 0 1; 1 1]
            @test G._xlvii_check_rays(A, [], lib) == false                  # no rays
            @test G._xlvii_check_rays(A, [[1, 0, 0]], lib) == true
            @test G._xlvii_check_rays(A, [[-1, -1, -1]], lib) == true
            B = reshape([1, -1], 2, 1)                                      # x ≤ -1 and -x ≤ -1: empty
            @test G._xlvii_check_rays(B, [[-1, -1]], lib) == false
            @test G._xlvii_check_rays(B, [[1, 1], [-1, -1]], lib) == false
            @test G._xlvii_check_rays(B, [[1, 1]], lib) == true
            @test G._xlvii_check_rays(B, [[1, -1]], lib) == false           # the point x = 1
        end

        @testset "issubseth / issubsetv / issubset (no type piracy)" begin
            p = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            q = polyhedron(vrep([[0, 0], [2, 0], [0, 2]]), lib)
            @test G._xlvii_issubseth(p, hrep(q))
            @test !G._xlvii_issubseth(q, hrep(p))
            @test G._xlvii_issubsetv(vrep(p), q)
            @test !G._xlvii_issubsetv(vrep(q), p)
            # was @test_broken: XLVII-47's Base.issubset(::Polyhedron, ::Polyhedron) was ambiguous
            @test G._xlvii_issubset(p, q)
            @test !G._xlvii_issubset(q, p)
            # alcyon defines no Base.issubset method on Polyhedra.jl types, and no `last`
            @test !any(m -> m.module === G && occursin("Polyhedra.", string(m.sig)), methods(issubset))
            @test G.last === Base.last
        end

        @testset "the subset walk (powerset_f / helper) on A = [1 0; 0 1; 1 1]" begin
            A = [1 0; 0 1; 1 1]
            m, d = size(A)
            cones = [G._xlvii_basis_cone(A, S, lib) for S in G.IterTools.subsets(1:m, d)]
            @test length(cones) == 3
            RK = G._xlvii_kernel(A, lib)                    # ker(Aᵀ) = span (1, 1, -1)
            @test raydirs(RK) == [] && length(collect(Polyhedra.lines(RK))) == 1
            D = Dict{Int,Vector{Any}}()
            G._xlvii_subsets!(D, cones, 1, length(cones), 0, nothing, RK, A, lib)
            @test collect(keys(D)) == [1]                   # only 1-dimensional chambers
            @test length(D[1]) == 4
            for ch in D[1]
                @test Polyhedra.dim(ch) == 1
                rs = raydirs(ch)
                @test length(rs) == 1
                @test rs[1] / rs[1][1] == [1, 1, -1]
            end
            @test count(ch -> raydirs(ch)[1][1] > 0, D[1]) == 3
        end

        @testset "minimal cells (`last`)" begin
            @test G._xlvii_minimal_cells(Any[]) == Any[]
            p = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            q = polyhedron(vrep([[0, 0], [2, 0], [0, 2]]), lib)
            r = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            # was @test_broken (the issubset ambiguity): the larger cell is dropped
            cells = G._xlvii_minimal_cells(Any[q, p])
            @test length(cells) == 1 && cells[1] === p
            @test length(G._xlvii_minimal_cells(Any[p, r])) == 1     # equal cells: one is kept
        end
    end

    @testset "chamber_complex(A; method = :subsets) (ChamberComplex.jl)" begin
        # was @test_broken (MatrixSpace / right_kernel of an old AbstractAlgebra)
        # ({x : A x ≤ b} is unbounded, U(A) = R^3; ker(Aᵀ) = span (1, 1, -1): the two half-lines)
        cc = G.chamber_complex([1 0; 0 1; 1 1]; method = :subsets)
        @test length(cc) == 2 && all(c -> c isa G.Polyhedron, cc)
        @test all(c -> G.dim(c) == 1 && G.ambient_dimension(c) == 3, cc)
        @test sort(vcat(G.rays.(cc)...)) == [[-1, -1, 1], [1, 1, -1]]
        # was @test_broken (`printf`): a rank-deficient A is an ArgumentError
        @test_throws ArgumentError G.chamber_complex([1 1; 1 1; 0 0]; method = :subsets)
        @test_throws ArgumentError G.chamber_complex([1 0; 0 1; 1 1]; method = :nosuch)

        # the top-dimensional cells are the chambers of the default walk, projected along the
        # translations A t onto ker(Aᵀ) (the walk keeps a representative of each ray modulo A t)
        project(A, v) = (A = Rational{BigInt}.(A); v - A * ((transpose(A) * A) \ (transpose(A) * v)))
        function same_chambers(A, P)
            sub = G.chamber_complex(P === nothing ? A : P; method = :subsets)
            top = maximum(G.dim, sub)
            subtop = [c for c in sub if G.dim(c) == top]
            walk = P === nothing ? G.chamber_complex(A) : G.chamber_complex(P)
            m = size(A, 1)
            walkp = [G.Polyhedron([zeros(Rational{BigInt}, m)]; rays = [project(A, r) for r in G.rays(c)])
                     for c in walk]
            return length(subtop) == length(walkp) && all(c -> any(==(c), walkp), subtop)
        end
        square = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        @test same_chambers([-1 0; 0 -1; 1 0; 0 1], square)
        cc = G.chamber_complex(square; method = :subsets)
        @test sort(G.dim.(cc)) == [1, 1, 2]                # the chamber and its two walls
        @test same_chambers([-1 0; 0 -1; 1 1], nothing)    # a triangle: one chamber
    end

    @testset "minkowski_decomposition(P; method = :normal_fan / :chamber)" begin
        # was @test_broken (Oscar): the two methods of MinkowskiDecomposition.jl and
        # MinDecompChamber.jl, ported off Oscar, give the same summands as the default method
        testSets = [
            "2d5m" => ([1 0; -1 0; 1 1; 0 -1; -1 1], [6, -2, 11, -1, 3]),
            "2d6m" => ([0 1; -1 -1; -1 0; 0 -1; 1 0; 1 1], [2, 1, 1, 1, 2, 3]),
            "3d10m" => ([0 1 1; 1 0 1; 1 0 0; 0 1 0; 0 0 -1; 0 0 1; 0 -1 0; 0 -1 1; -1 0 0; -1 0 1],
                        [4, 4, 3, 3, 0, 2, 0, 1, 0, 1]),
            "4d6m" => (-[0 0 1 0; -1 -1 -1 1; -1 1 -1 -1; 1 0 0 0; 1 1 1 1; -1 -1 -1 -1], [0, 1, 1, 0, -1, 3]),
        ]
        polytopes = [k => G.Polytope(A, b) for (k, (A, b)) in testSets]
        append!(polytopes, [
            "square" => G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]]),
            "hexagon" => G.Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]]),
            "triangle" => G.Polytope([[0, 0], [1, 0], [0, 1]]),
            "simplex" => G.Polytope([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        ])
        @testset "$name" for (name, P) in polytopes
            base = sort(canon.(G.indecomposable_summands(P)))
            for method in (:type_cone, :normal_fan, :chamber)
                @test sort(canon.(G.indecomposable_summands(P; method))) == base
                D = G.minkowski_decomposition(P; method)
                @test all(d -> d isa G.Polytope, D) && sum(D) == P
                @test G.isdecomposable(P; method) == (length(base) > 1)
            end
        end
        # the Polyhedra.jl level: CalculateSummands(A, b; method)
        A, b = [1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0]
        @test length(G.CalculateSummands(A, b; ignoreScaling = true, method = :normal_fan)) == 2
        @test length(G.CalculateSummands(A, b; ignoreScaling = true, method = :chamber)) == 2
        @test_throws ArgumentError G.minkowski_decomposition(polytopes[1][2]; method = :nosuch)
        # every cone of the normal fan of the square: 4 rays (facets) and 4 maximal cones (vertices)
        sq = G.Polytope([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])
        faces = G._xlvii_normal_fan_faces([1 0; -1 0; 0 1; 0 -1], sq)
        @test sort(faces) == [[1], [1, 3], [1, 4], [2], [2, 3], [2, 4], [3], [4]]
    end
end
