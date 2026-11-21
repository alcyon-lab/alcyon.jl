# Tests of src/Geometry/polyhedra.jl, polytopes.jl, polyhedra_backend.jl and fans.jl:
# alcyon's Polyhedron / Polytope (H/V-representations, Polyhedra.jl backend), faces,
# containment, intersection, Minkowski sum, cones as polyhedra, normal fans
# (consolidation step 3).
# Authors of the tested code: Zafeirakis Zafeirakopoulos (alcyon; consolidation step 3) and
# İsmail Tapan (the helpers of MinkowskiDecomposition); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
import Polyhedra, CDDLib

const G = alcyon.Geometry
using alcyon.Geometry: Polyhedron, Polytope, PolyhedralCone, PolyhedralFan

sortv(x) = sort(x)

@testset "Geometry: polyhedra" begin
    @testset "unit square: H <-> V" begin
        H = Polytope([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])
        V = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        @test H isa Polytope{Rational{BigInt}} && H isa G.AbstractPolytope && H isa G.AbstractPolyhedron
        @test V.inequalities === nothing                         # lazily computed
        @test sortv(G.vertices(H)) == [[0, 0], [0, 1], [1, 0], [1, 1]]
        A, b = G.inequalities(V)
        @test size(A) == (4, 2) && V.inequalities !== nothing      # cached
        @test sortv([[A[i, :]; b[i]] for i in 1:4]) == [[-1, 0, 0], [0, -1, 0], [0, 1, 1], [1, 0, 1]]
        @test H == V
        @test G.dim(H) == 2 && G.ambient_dimension(H) == 2 && G.isbounded(H) && !isempty(H)
        @test G.nfacets(H) == 4 && length(G.facets(V)) == 4
        @test G.f_vector(H) == [4, 4]
        @test length(G.faces(H, 0)) == 4 && length(G.faces(H, 1)) == 4
        @test G.faces(H, 2) == [H] && isempty(G.vertices(only(G.faces(H, -1))))
        @test all(e -> length(G.vertices(e)) == 2, G.faces(H, 1))
        # round trip through both representations
        H2 = Polytope(G.vertices(H))
        V2 = Polytope(G.inequalities(V)...)
        @test H2 == H && V2 == V && sortv(G.vertices(V2)) == sortv(G.vertices(V))
        # redundant inequality and implicit equations are cleaned up
        R = Polytope([1 0; -1 0; 0 1; 0 -1; 1 1], [1, 0, 1, 0, 5])
        @test G.nfacets(R) == 4 && R == H
        seg = Polytope([1 0; -1 0; 0 1; 0 -1], [1, 0, 0, 0])   # y ≤ 0 and -y ≤ 0: y = 0
        @test G.dim(seg) == 1 && size(G.equations(seg)[1], 1) == 1 && G.nfacets(seg) == 2
        @test G.f_vector(seg) == [2]
    end

    @testset "box (concept-placement pass: from alcyon.Visualization)" begin
        B = G.box([0, 0], [1, 1])
        @test B isa Polytope{Rational{BigInt}} && B == Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        @test sortv(G.vertices(G.box([-1, -1, -1], [1, 1, 1]))) == sortv([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)])
        @test G.box([0.0, 0.0], [2.0, 1.0]) isa Polytope{Float64} && [1.5, 0.5] in G.box([0.0, 0.0], [2.0, 1.0])
        @test G.dim(G.box([0, 0], [0, 1])) == 1                     # degenerate boxes are allowed
        @test_throws DimensionMismatch G.box([0, 0], [1])
        @test_throws ArgumentError G.box([1, 0], [0, 1])
    end

    @testset "simplex" begin
        S = Polytope([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        @test G.dim(S) == 3 && G.nfacets(S) == 4
        @test G.f_vector(S) == [4, 6, 4]
        @test length(G.faces(S, 2)) == 4 && all(F -> G.dim(F) == 2, G.faces(S, 2))
        A, b = G.inequalities(S)
        @test Polytope(A, b) == S
        @test [1 // 4, 1 // 4, 1 // 4] in S && !([1, 1, 1] in S) && [0, 0, 0] in S
        # a simplex given with equations: the standard 2-simplex in R^3
        T = Polytope(-[1 0 0; 0 1 0; 0 0 1], [0, 0, 0]; equations = ([1 1 1], [1]))
        @test G.dim(T) == 2 && length(G.vertices(T)) == 3 && G.f_vector(T) == [3, 3]
        @test sortv(G.vertices(T)) == [[0, 0, 1], [0, 1, 0], [1, 0, 0]]
        @test !([1, 1, 0] in T) && [1 // 3, 1 // 3, 1 // 3] in T
    end

    @testset "unbounded polyhedron with a ray and a line" begin
        U = Polyhedron([[1, 0, 0]]; rays = [[1, 0, 0]], lines = [[0, 1, 0]])
        @test !G.isbounded(U) && !G.ispointed(U) && G.dim(U) == 2
        A, b, C, d = G.hrepresentation(U)                 # x ≥ 1, z = 0
        @test size(A, 1) == 1 && size(C, 1) == 1
        @test [2, -7, 0] in U && !([0, 0, 0] in U) && !([2, 0, 1] in U)
        U2 = Polyhedron(A, b; equations = (C, d))
        @test U2 == U
        V, R, L = G.vrepresentation(U2)
        @test length(V) == 1 && V[1][1] == 1 && V[1][3] == 0
        @test R == [[1, 0, 0]] && length(L) == 1 && L[1][[1, 3]] == [0, 0]
        @test_throws ArgumentError Polytope(A, b; equations = (C, d))   # unbounded
        @test_throws ArgumentError Polytope(U)
        @test_throws ArgumentError G.faces(U, 0)
        H = Polyhedron([-1 0; 0 -1], [0, 0])                 # the positive quadrant
        @test G.vertices(H) == [[0, 0]] && sortv(G.rays(H)) == [[0, 1], [1, 0]] && isempty(G.lines(H))
        E = Polyhedron([1 0; -1 0], [0, -1])                 # x ≤ 0 and x ≥ 1: empty
        @test isempty(E) && G.dim(E) == -1
    end

    @testset "containment, intersection, equality" begin
        sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        @test [1 // 2, 1] in sq && !([2, 0] in sq)
        @test_throws DimensionMismatch [1, 2, 3] in sq
        @test issubset(Polytope([[0, 0], [1, 1]]), sq) && !issubset(sq, Polytope([[0, 0], [1, 1]]))
        @test issubset(sq, Polyhedron([-1 0; 0 -1], [0, 0]))             # in the quadrant
        @test !issubset(Polyhedron([-1 0; 0 -1], [0, 0]), sq)
        I = intersect(sq, sq + [1 // 2, 1 // 2])
        @test I isa Polytope && I == Polytope([[1 // 2, 1 // 2], [1, 1 // 2], [1 // 2, 1], [1, 1]])
        @test intersect(Polyhedron([-1 0; 0 -1], [0, 0]), Polyhedron([1 0; 0 1], [1, 1])) == sq
        @test sq == Polyhedron(sq) && hash(sq) == hash(Polyhedron(sq))
        @test sq != 2 * sq && 2 * sq == Polytope([[0, 0], [2, 0], [0, 2], [2, 2]])
        @test G.translate(sq, [1, 1]) == Polytope([[1, 1], [2, 1], [1, 2], [2, 2]])
    end

    @testset "Minkowski sum" begin
        sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        hexagon = sq + Polytope([[0, 0], [1, 1]])            # square + diagonal segment
        @test hexagon isa Polytope && length(G.vertices(hexagon)) == 6
        @test hexagon == Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]])
        rectangle = sq + Polytope([[0, 0], [2, 0]])          # square + parallel segment
        @test length(G.vertices(rectangle)) == 4
        @test rectangle == Polytope([[0, 0], [3, 0], [0, 1], [3, 1]])
        @test sq + Polytope([[0, 0]]) == sq
        # polyhedron + polytope: unbounded
        Q = Polyhedron([-1 0; 0 -1], [0, 0]) + sq
        @test Q isa Polyhedron && Q == Polyhedron([-1 0; 0 -1], [0, 0])
        # H-given summands are converted
        @test Polytope([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0]) + Polytope([[0, 0], [1, 1]]) == hexagon
    end

    @testset "Polyhedra.jl objects and libraries" begin
        lib = CDDLib.Library(:exact)
        p = Polyhedra.polyhedron(Polyhedra.vrep([[0, 0], [1, 0], [0, 1]]), lib)
        T = Polytope(p)
        @test T isa Polytope && length(G.vertices(T)) == 3 && G.library(T) === lib
        @test Polyhedron(p) == T
        b = G.backend(T)
        @test b isa Polyhedra.Polyhedron && G.backend(T) === b             # cached
        @test convert(Polyhedra.Polyhedron, T) === b
        @test Polytope(Polyhedra.polyhedron(Polyhedra.hrep([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0]), lib)) ==
              Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        # a selectable backend library, and floating-point data
        F = Polytope([1.0 0; -1 0; 0 1; 0 -1], [1.0, 0, 1, 0]; lib = CDDLib.Library(:float))
        @test F isa Polytope{Float64} && G.library(F) isa CDDLib.Library
        @test length(G.vertices(F)) == 4 && [0.5, 0.5] in F && !([1.5, 0.5] in F)
        @test G.f_vector(F) == [4, 4]
        @test eltype(Polytope([[0, 0], [1, 0], [0, 1]])) == Rational{BigInt}
        @test_throws ArgumentError Polyhedron(Vector{Int}[])
        @test_throws DimensionMismatch Polyhedron([1 0; 0 1], [1, 2, 3])
    end

    @testset "cones as polyhedra" begin
        c = PolyhedralCone([[1, 0], [0, 1], [1, 1]], [0, 0])               # not simplicial
        P = Polyhedron(c)
        @test P == Polyhedron([-1 0; 0 -1], [0, 0]) && length(G.rays(P)) == 2
        A, b, e = G.hrepresentation(c)                                     # through the backend
        @test sortv([A[i, :] for i in 1:size(A, 1)]) == [[0, 1], [1, 0]] && b == [0, 0] && all(e)
        @test [1, 2] in c && !([-1, 2] in c)
        @test_throws ArgumentError G.hrepresentation(PolyhedralCone([[1, 0], [0, 1], [1, 1]], [0, 0], [true, false, false]))
        # half-open simplicial cones: containment from the coordinates
        o = PolyhedralCone([[1, 0], [0, 1]], [0, 0], [true, false])          # λ_(1,0) > 0
        @test [1, 1] in o && [1, 0] in o && !([0, 1] in o) && !([0, 0] in o)
        # V-representation of a non-square H-representation, via Polyhedron
        k = PolyhedralCone(Polyhedron([-1 0 0; 0 -1 0], [0, 0]))           # x, y ≥ 0, z free
        @test k.apex == [0, 0, 0] && length(k.rays) == 4
        @test sortv([r.direction for r in k.rays]) == [[0, 0, -1], [0, 0, 1], [0, 1, 0], [1, 0, 0]]
        @test G.dim(k) == 3
        @test PolyhedralCone(Polyhedron([[1, 1]]; rays = [[2, 4]])).rays[1].direction == [1, 2]
        @test_throws ArgumentError PolyhedralCone(Polyhedron([[0, 0], [1, 0]]))   # two vertices
    end

    @testset "normal fan" begin
        sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
        F = G.normal_fan(sq)
        @test F isa PolyhedralFan && F isa G.AbstractPolyhedralComplex
        @test length(F) == 4 && G.ambient_dimension(F) == 2 && G.dim(F) == 2
        @test all(c -> G.dim(c) == 2 && length(c.rays) == 2 && c.apex == [0, 0], F)
        # the cone of the vertex (1, 1) is the positive quadrant
        @test any(c -> sortv([r.direction for r in c.rays]) == [[0, 1], [1, 0]], G.maximal_cones(F))
        # the four cones cover R^2 (every lattice point of a box lies in one), and meet only
        # on the axes
        @test all(x -> x in F, [[a, b] for a in -3:3 for b in -3:3])
        @test all(x -> count(c -> x in c, F) == 1, [[a, b] for a in (-2, -1, 1, 2) for b in (-2, -1, 1, 2)])
        @test count(c -> [0, 0] in c, F) == 4
        # a triangle: three cones; the normal cone of a vertex is where the functional is maximal
        T = Polytope([[0, 0], [1, 0], [0, 1]])
        FT = G.normal_fan(T)
        @test length(FT) == 3 && all(c -> G.dim(c) == 2, FT)
        V = G.vertices(T)
        for (v, c) in zip(V, FT.cones), w in ([1, 2], [-3, 1], [2, -5], [-1, -1])
            if w in c
                @test all(u -> sum(w .* v) >= sum(w .* u), V)
            end
        end
        # a segment in R^2 (not full-dimensional): half-planes
        FS = G.normal_fan(Polytope([[0, 0], [1, 0]]))
        @test length(FS) == 2 && all(c -> G.dim(c) == 2, FS)
        @test G.normal_fan(Polyhedron(sq)) isa PolyhedralFan
        @test length(PolyhedralFan()) == 0 && G.dim(PolyhedralFan()) == -1
    end
end
