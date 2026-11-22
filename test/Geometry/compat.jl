# Tests for alcyon.Polyhedra (formerly src/Polyhedra.jl, which included src/Geometry/
# Polyhedron.jl, Polytope.jl, Fan.jl, AbstractPolyhedralComplex.jl, and re-exported Vertex, Ray
# and the cones of alcyon.Geometry). Consolidation step 3: all these types are in
# alcyon.Geometry (polyhedra.jl, polytopes.jl, fans.jl); alcyon.Polyhedra is a deprecated alias
# module (src/Geometry/compat.jl) and the tests below go through it.
#
# Consolidation step 1: alcyon's Ray (Point/Vertex fields) and Cone were merged with those of
# İsmail Tapan's Polyhedral Omega implementation into alcyon.Geometry.Ray (plain vectors) and
# alcyon.Geometry.PolyhedralCone (src/Geometry/cones.jl); `Polyhedra.Cone` is a deprecated alias of PolyhedralCone. The tests below were
# adapted: ray coordinates are `r.direction` (was `r.direction.coordinates`), apices are
# vectors (was a Vertex), `openness` (was the misspelled `openess`), and the rays of a cone are
# kept sorted (canonical form), so expected rays/openness are listed in that order.
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). Was test/core/polyhedra.jl until the
# concept-placement pass (2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/Geometry/compat.jl

using Test
using alcyon

const P = alcyon.Polyhedra
coords(r::P.Ray) = r.direction

@testset "alcyon.Polyhedra" begin

    @testset "type hierarchy" begin
        @test P.Cone{Int} <: P.AbstractPolyhedron
        @test P.Polyhedron <: P.AbstractPolyhedron
        @test P.Polytope <: P.AbstractPolytope
        @test P.PolyhedralFan <: P.AbstractPolyhedralComplex
        for T in (P.simplicial, P.pointed, P.fulldimensional, P.forward)
            @test T <: P.ConeProperty
        end
        @test isabstracttype(P.AbstractCone)
        # consolidation step 3: Polyhedron and Polytope are no longer empty skeletons built from
        # `nothing`s (Polyhedron(nothing, ...), Polytope(nothing, nothing, nothing)); they are
        # built from an H- or V-representation, and their fields vertices, inequalities, ...
        # are caches that stay `nothing` until computed (tested in test/Geometry/).
        @test P.Polyhedron([[0, 0]]) isa P.Polyhedron
        @test P.Polytope(reshape([1, -1], 2, 1), [1, 0]; check = false).vertices === nothing
        @test P.Polytope <: P.AbstractPolyhedron && P.Polyhedron{Int} <: P.AbstractPolyhedron
        @test P.PolyhedralFan() isa P.AbstractPolyhedralComplex
        # normal_fan(::Polytope) was an empty stub; it returned nothing, which failed the
        # declared return type ::PolyhedralFan.
        @test (try P.normal_fan(P.Polytope([[0, 0], [1, 0], [0, 1]])) isa P.PolyhedralFan catch; false end)   # fixed in consolidation step 3
    end

    @testset "Vertex" begin
        v = P.Vertex([1, 2])
        @test v.coordinates == [1, 2] && v.dimension == 2
        @test v.dimension isa Int32
        @test (v + P.Vertex([3, 4])).coordinates == [4, 6]
        @test (v - P.Vertex([3, 4])).coordinates == [-2, -2]
        @test (v + [1, 1]).coordinates == [2, 3]
        @test (v - [1, 1]).coordinates == [0, 1]
        @test sprint(show, v) == "Vertex{::Int64}(1, 2)"
    end

    @testset "Ray constructors" begin
        r = P.Ray{Int}([1, 2])
        @test coords(r) == [1, 2]
        @test r.apex == [0, 0]
        r2 = P.Ray{Int}(alcyon.Geometry.Point([3, 4]))
        @test coords(r2) == [3, 4] && r2.apex == [0, 0]
        r3 = P.Ray{Int}([1, 1], P.Vertex([5, 5]))
        @test r3.apex == [5, 5]
        @test sprint(show, r) == "Ray{::Int64} (1, 2) apex: (0, 0)"
        # there was no untyped Ray(...) constructor (a @test_throws MethodError); the merged Ray
        # has the untyped constructor of the Polyhedral Omega implementation
        @test P.Ray([1, 2]) == r
        # A ray is not built from a matrix: the Ray constructors (src/Geometry/cones.jl) take a
        # vector, a Ray or a point, and none accepts an AbstractMatrix (the old Ray{T}(::Array{T})
        # method, which called a missing 2-argument Point constructor, was removed in
        # consolidation step 1; review fix, 2026: no longer recorded as a bug).
        @test_throws MethodError P.Ray{Int}([1 2; 3 4])
    end

    @testset "Ray arithmetic" begin
        a = P.Ray{Int}([1, 2]); b = P.Ray{Int}([3, 4])
        @test coords(a + b) == [4, 6]
        @test coords(a - b) == [-2, -2]
        @test coords(a * 3) == [3, 6]
        @test coords(3 * a) == [3, 6]
        @test coords(-a) == [-1, -2]
        c = P.Ray{Int}([1, 2], P.Vertex([5, 5])) + P.Ray{Int}([1, 1], P.Vertex([1, 1]))
        @test coords(c) == [2, 3] && c.apex == [6, 6]
    end

    @testset "isforward / flip / flip! on Ray" begin
        @test P.isforward(P.Ray{Int}([1, -5]))
        @test P.isforward(P.Ray{Int}([0, 2]))
        @test !P.isforward(P.Ray{Int}([0, -2]))
        @test !P.isforward(P.Ray{Int}([-1, 7]))
        # BUG: for the zero ray the loop falls through and isforward returns `nothing`.
        @test_broken P.isforward(P.Ray{Int}([0, 0])) isa Bool
        @test P.isforward(P.Ray{Int}([0, 0])) === nothing

        f = P.flip(P.Ray{Int}([1, -2]))
        @test coords(f) == [-1, 2]
        @test P.isforward(P.flip(P.Ray{Int}([-1, 2])))
        # flip(ray) rebuilt the ray from its direction only and dropped the apex.
        @test P.flip(P.Ray{Int}([1, -2], P.Vertex([5, 5]))).apex == [5, 5]   # fixed in consolidation step 1
        # flip!(ray) assigned to a field of the immutable struct Ray -> always errored (the
        # @test_throws ErrorException that pinned this is replaced by the correct behaviour).
        r = P.Ray{Int}([1, -2])
        @test (try P.flip!(r); coords(r) == [-1, 2] catch; false end)   # fixed in consolidation step 1
    end

    @testset "primitive" begin
        @test coords(P.primitive(P.Ray{Int}([2, 4, 6]))) == [1, 2, 3]
        @test coords(P.primitive(P.Ray{Int}([-4, 6]))) == [-2, 3]
        @test coords(P.primitive(P.Ray{Int}([3, 0, 6]))) == [1, 0, 2]
        @test coords(P.primitive(P.Ray{Int}([0, 0]))) == [0, 0]       # g == 0 handled
        @test P.primitive(P.Ray{Int}([3, 0, 6], P.Vertex([1, 1, 1]))).apex == [1, 1, 1]
        @test coords(P.primitive(P.Ray{Rational{Int}}([2//1, 4//1]))) == [1//1, 2//1]
        # non-integral entries are left untouched
        @test coords(P.primitive(P.Ray{Float64}([2.5, 4.5]))) == [2.5, 4.5]
        # for Float64 rays with integral entries, `e // g` was undefined for floats.
        @test (try coords(P.primitive(P.Ray{Float64}([2.0, 4.0]))) == [1.0, 2.0] catch; false end)   # fixed in consolidation step 1
        # BUG (questionable semantics): rational rays like (1/2, 1/3) are not scaled to the
        # primitive integer vector (3, 2); only the integral entries are used for the gcd.
        @test_broken coords(P.primitive(P.Ray{Rational{Int}}([1//2, 1//3]))) == [3//1, 2//1]
    end

    @testset "Cone (V-representation)" begin
        c = P.Cone([[2, 0], [0, 3]], [0, 0], [true, false])
        @test c isa P.Cone{Int}
        @test [coords(r) for r in c.rays] == [[0, 1], [1, 0]]     # rays made primitive (and sorted)
        @test c.apex == [0, 0]
        # the field was called `openess`; consolidation step 1: `openness` (permuted with the rays)
        @test c.openness == [false, true]
        @test c.sign === true
        @test P.Cone([[1, 0]], [0, 0], [true], false).sign === false
        c2 = P.Cone([P.Ray{Int}([4, 2])], [1, 1], [true])
        @test coords(c2.rays[1]) == [2, 1]
        @test c2.apex == [1, 1]
        @test P.vrep_matrix(P.Cone([[1, 0], [0, -1]], [0, 0], [true, true])) == [0 1; -1 0]   # sorted rays
        s = sprint(show, c)
        @test occursin("Cone{::Int64}", s) && occursin("Ray{::Int64} (1, 0)", s) && occursin("Sign:", s)
        # H-rep fields are not set by the V-rep constructors (they were left undefined; now
        # `nothing`, computed on demand), nor are the properties
        @test c.A === nothing && isempty(c.properties)
        # Cone with Float64 rays failed because primitive() failed on floats (see above).
        @test (try P.Cone([[1.0, 0.0]], [0.0, 0.0], [true]) isa P.Cone catch; false end)   # fixed in consolidation step 1
    end

    @testset "Cone (H-representation)" begin
        A = [1 0; 0 1]; b = [0, 0]
        # The keyword default `e::Vector{Bool}=Nothing` had the wrong type (Nothing is a
        # type, not a Vector{Bool}), so calling without `e` was a MethodError. Moreover the
        # fallback `[true for i in 1::size(b)[1]]` used `::` (type assertion) instead of `:`.
        # (The @test_throws MethodError that pinned the bugs are replaced by the correct behaviour.)
        @test (try P.Cone(A, b) isa P.Cone catch; false end)   # fixed in consolidation step 1
        @test P.Cone(A, b).apex == [0, 0] && P.Cone(A, b).A == A
        # Even with `e` given, `new{T}(Nothing, Nothing, Nothing, A, b, e)` passed the type
        # `Nothing` (not `nothing`) as apex and put A, b, e into the sign/A/b slots.
        @test (try redirect_stdout(() -> P.Cone(A, b; e = [true, true]), devnull) isa P.Cone catch; false end)   # fixed in consolidation step 1
        @test P.Cone(A, b; e = [true, false]).openness == [true, false]
    end

    @testset "isforward / flip / flip! on Cone" begin
        c = P.Cone([[1, 0], [0, -1]], [0, 0], [true, true])
        # isforward(::Cone) read cone.properties, which the constructors never set
        # (UndefRefError); also its loop returned false when a ray IS forward (inverted test).
        # (The @test_throws UndefRefError that pinned this is replaced by the correct behaviour.)
        @test (try P.isforward(c) == false catch; false end)   # fixed in consolidation step 1
        @test P.isforward(P.flip(c))

        f = P.flip(c)
        @test [coords(r) for r in f.rays] == [[0, 1], [1, 0]]
        @test f.openness == [false, true]         # openness toggled for the flipped ray (0,1)
        @test f.sign === false                    # one flip -> sign changes
        @test c.openness == [true, true]          # original untouched
        ff = P.flip(P.Cone([[1, 0], [0, -1]], [0, 0], [true, true], false))
        @test ff.sign === true
        g = P.flip(P.Cone([[-1, 0], [0, -1]], [0, 0], [true, true]))
        @test g.sign === true && g.openness == [false, false]
        # The docstring documented flip!(cone), but only a non-mutating flip(cone) existed.
        @test hasmethod(P.flip!, Tuple{P.Cone{Int}})   # fixed in consolidation step 1
        P.flip!(c)
        @test c == f && c.sign === false
    end
end
