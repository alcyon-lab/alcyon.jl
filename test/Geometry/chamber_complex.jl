# Tests of the chamber complex of a matrix, packages/Geometry/chamber_complex.jl:
# chamber_complex(A; method = :walk) (MinkowskiDecomposition, İsmail Tapan) and
# chamber_complex(A; method = :subsets) with its helpers (XLVII-47, alcyon-lab branch
# minkDecomp), and the generic helpers on Polyhedra.jl polyhedra of cones.jl that :subsets uses.
# This file was XLVII-47's test/minkdecomp/runtests.jl (packages/Geometry/alternatives/test/
# runtests.jl from consolidation step 3, moved with git mv to test/minkowski_alternatives.jl when
# the code was ported off Oscar into alcyon.Geometry, clean-up of 2026, and renamed by concept
# with git mv in the same clean-up: its Minkowski decomposition testset (method = :normal_fan /
# :chamber) moved to minkowski_decomposition.jl, whose chamber complex testset (:walk) moved
# here). Until the port the code was not loaded by alcyon and the file ran in its own
# environment, with 5 @test_broken: Base.issubset on two Polyhedra.jl polyhedra (ambiguous with
# Polyhedra's own method), `last` (the same), ChamberComplex(A) (removed AbstractAlgebra API),
# ChamberComplex of a rank-deficient A (`printf`), and the Oscar part. They are real tests now.
# See packages/Geometry/benchmarks/minkowski_methods.jl for larger chamber complexes.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon
using Polyhedra
import CDDLib

const G = alcyon.Geometry
const lib = CDDLib.Library(:exact)

raydirs(p) = sort([Vector{Rational{BigInt}}(Polyhedra.coord(r)) for r in Polyhedra.rays(p)])

@testset "chamber complex (chamber_complex.jl)" begin

    # from minkowski_decomposition.jl (clean-up of 2026)
    @testset "chamber_complex(A; method = :walk) (MinkowskiDecomposition)" begin
        square = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        cc = G.chamber_complex(square)                # cones in the space R^4 of right-hand sides
        @test length(cc) == 1 && cc[1] isa G.Polyhedron
        @test G.ambient_dimension(cc[1]) == 4 && G.dim(cc[1]) == 2
        @test G.vertices(cc[1]) == [[0, 0, 0, 0]] && isempty(G.lines(cc[1]))
        @test sort(G.rays(cc[1])) == [[0, 1, 0, 0], [1, 0, 0, 0]]
        A = [-1 0; 0 -1; 1 0; 0 1; 1 1]               # a square with a cut corner (pentagon)
        cc = G.chamber_complex(A)
        @test length(cc) == 1 && G.dim(cc[1]) == 3 && length(G.rays(cc[1])) == 3
        # the same as the Polyhedra.jl version
        @test G.Polyhedron(G.ChamberComplex(A)[1]) == cc[1]
    end

    @testset "helpers of ChamberComplex.jl (XLVII-47)" begin
        @testset "basis cones (find_Is)" begin
            # C_S = span(columns of A) + cone(e_i : i ∉ S)
            A = [1 0; 0 1; 1 1]
            C = G._basis_cone(A, [1, 2], lib)
            @test Polyhedra.dim(C) == 3
            @test G._polyhedra_in([1, 1, 2], C) && G._polyhedra_in([0, 0, 5], C)   # tight at (1,1), slack in row 3
            @test !G._polyhedra_in([0, 0, -1], C)                             # x = 0, y = 0, x + y ≤ -1: no
            @test length(collect(Polyhedra.lines(C))) == 2
        end

        @testset "CheckR" begin
            A = [1 0; 0 1; 1 1]
            @test G._check_cell_rays(A, [], lib) == false                  # no rays
            @test G._check_cell_rays(A, [[1, 0, 0]], lib) == true
            @test G._check_cell_rays(A, [[-1, -1, -1]], lib) == true
            B = reshape([1, -1], 2, 1)                                      # x ≤ -1 and -x ≤ -1: empty
            @test G._check_cell_rays(B, [[-1, -1]], lib) == false
            @test G._check_cell_rays(B, [[1, 1], [-1, -1]], lib) == false
            @test G._check_cell_rays(B, [[1, 1]], lib) == true
            @test G._check_cell_rays(B, [[1, -1]], lib) == false           # the point x = 1
        end

        @testset "issubseth / issubsetv / issubset (no type piracy)" begin
            p = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            q = polyhedron(vrep([[0, 0], [2, 0], [0, 2]]), lib)
            @test G._polyhedron_issubset_h(p, hrep(q))
            @test !G._polyhedron_issubset_h(q, hrep(p))
            @test G._polyhedron_issubset_v(vrep(p), q)
            @test !G._polyhedron_issubset_v(vrep(q), p)
            # was @test_broken: XLVII-47's Base.issubset(::Polyhedron, ::Polyhedron) was ambiguous
            @test G._polyhedron_issubset(p, q)
            @test !G._polyhedron_issubset(q, p)
            # alcyon defines no Base.issubset method on Polyhedra.jl types, and no `last`
            @test !any(m -> m.module === G && occursin("Polyhedra.", string(m.sig)), methods(issubset))
            @test G.last === Base.last
        end

        @testset "the subset walk (powerset_f / helper) on A = [1 0; 0 1; 1 1]" begin
            A = [1 0; 0 1; 1 1]
            m, d = size(A)
            cones = [G._basis_cone(A, S, lib) for S in G.IterTools.subsets(1:m, d)]
            @test length(cones) == 3
            RK = G._left_kernel_polyhedron(A, lib)                    # ker(Aᵀ) = span (1, 1, -1)
            @test raydirs(RK) == [] && length(collect(Polyhedra.lines(RK))) == 1
            D = Dict{Int,Vector{Any}}()
            G._chamber_complex_subsets!(D, cones, 1, length(cones), 0, nothing, RK, A, lib)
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
            @test G._minimal_cells(Any[]) == Any[]
            p = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            q = polyhedron(vrep([[0, 0], [2, 0], [0, 2]]), lib)
            r = polyhedron(vrep([[0, 0], [1, 0], [0, 1]]), lib)
            # was @test_broken (the issubset ambiguity): the larger cell is dropped
            cells = G._minimal_cells(Any[q, p])
            @test length(cells) == 1 && cells[1] === p
            @test length(G._minimal_cells(Any[p, r])) == 1     # equal cells: one is kept
        end
    end

    @testset "chamber_complex(A; method = :subsets) (XLVII-47's ChamberComplex.jl)" begin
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
end
