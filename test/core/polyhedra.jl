# Tests for alcyon.Polyhedra (src/Polyhedra.jl, which includes packages/Geometry/src/
# Vertex.jl, Ray.jl, Polyhedron.jl, Polytope.jl, Cone.jl, Fan.jl, AbstractPolyhedron.jl, ...).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/polyhedra.jl

using Test
using alcyon

const P = alcyon.Polyhedra
coords(r::P.Ray) = r.direction.coordinates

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
        @test P.Polyhedron(nothing, nothing, nothing, nothing, nothing) isa P.Polyhedron
        @test P.Polytope(nothing, nothing, nothing).vertices === nothing
        @test P.PolyhedralFan() isa P.AbstractPolyhedralComplex
        # BUG: normal_fan(::Polytope) is an empty stub; it returns nothing, which fails the
        # declared return type ::PolyhedralFan.
        @test_broken (try P.normal_fan(P.Polytope(nothing, nothing, nothing)) isa P.PolyhedralFan catch; false end)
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
        @test r.apex.coordinates == [0, 0]
        r2 = P.Ray{Int}(alcyon.Geometry.Point([3, 4]))
        @test coords(r2) == [3, 4] && r2.apex.coordinates == [0, 0]
        r3 = P.Ray{Int}([1, 1], P.Vertex([5, 5]))
        @test r3.apex.coordinates == [5, 5]
        @test sprint(show, r) == "Ray{::Int64} (1, 2) apex: (0, 0)"
        # there is no untyped Ray(...) constructor
        @test_throws MethodError P.Ray([1, 2])
        # BUG: Ray{T}(::Array{T}) (used for non-vector arrays) calls Point(direction, n),
        # a 2-argument Point constructor that does not exist.
        @test_broken (try P.Ray{Int}([1 2; 3 4]) isa P.Ray catch; false end)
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
        @test coords(c) == [2, 3] && c.apex.coordinates == [6, 6]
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
        # BUG: flip(ray) rebuilds the ray from its direction only and drops the apex.
        @test_broken P.flip(P.Ray{Int}([1, -2], P.Vertex([5, 5]))).apex.coordinates == [5, 5]
        # BUG: flip!(ray) assigns to a field of the immutable struct Ray -> always errors.
        r = P.Ray{Int}([1, -2])
        @test_broken (try P.flip!(r); coords(r) == [-1, 2] catch; false end)
        @test_throws ErrorException P.flip!(r)
    end

    @testset "primitive" begin
        @test coords(P.primitive(P.Ray{Int}([2, 4, 6]))) == [1, 2, 3]
        @test coords(P.primitive(P.Ray{Int}([-4, 6]))) == [-2, 3]
        @test coords(P.primitive(P.Ray{Int}([3, 0, 6]))) == [1, 0, 2]
        @test coords(P.primitive(P.Ray{Int}([0, 0]))) == [0, 0]       # g == 0 handled
        @test P.primitive(P.Ray{Int}([3, 0, 6], P.Vertex([1, 1, 1]))).apex.coordinates == [1, 1, 1]
        @test coords(P.primitive(P.Ray{Rational{Int}}([2//1, 4//1]))) == [1//1, 2//1]
        # non-integral entries are left untouched
        @test coords(P.primitive(P.Ray{Float64}([2.5, 4.5]))) == [2.5, 4.5]
        # BUG: for Float64 rays with integral entries, `e // g` is undefined for floats.
        @test_broken (try coords(P.primitive(P.Ray{Float64}([2.0, 4.0]))) == [1.0, 2.0] catch; false end)
        # BUG (questionable semantics): rational rays like (1/2, 1/3) are not scaled to the
        # primitive integer vector (3, 2); only the integral entries are used for the gcd.
        @test_broken coords(P.primitive(P.Ray{Rational{Int}}([1//2, 1//3]))) == [3//1, 2//1]
    end

    @testset "Cone (V-representation)" begin
        c = P.Cone([[2, 0], [0, 3]], [0, 0], [true, false])
        @test c isa P.Cone{Int}
        @test [coords(r) for r in c.rays] == [[1, 0], [0, 1]]     # rays made primitive
        @test c.apex.coordinates == [0, 0]
        @test c.openess == [true, false]
        @test c.sign === true
        @test P.Cone([[1, 0]], [0, 0], [true], false).sign === false
        c2 = P.Cone([P.Ray{Int}([4, 2])], [1, 1], [true])
        @test coords(c2.rays[1]) == [2, 1]
        @test c2.apex.coordinates == [1, 1]
        @test P.vrep_matrix(P.Cone([[1, 0], [0, -1]], [0, 0], [true, true])) == [1 0; 0 -1]
        s = sprint(show, c)
        @test occursin("Cone{::Int64}", s) && occursin("Ray{::Int64} (1, 0)", s) && occursin("Sign:", s)
        # H-rep fields are left undefined by the V-rep constructors
        @test !isdefined(c, :A) && !isdefined(c, :properties)
        # BUG: Cone with Float64 rays fails because primitive() fails on floats (see above).
        @test_broken (try P.Cone([[1.0, 0.0]], [0.0, 0.0], [true]) isa P.Cone catch; false end)
    end

    @testset "Cone (H-representation)" begin
        A = [1 0; 0 1]; b = [0, 0]
        # BUG: the keyword default `e::Vector{Bool}=Nothing` has the wrong type (Nothing is a
        # type, not a Vector{Bool}), so calling without `e` is a MethodError. Moreover the
        # fallback `[true for i in 1::size(b)[1]]` uses `::` (type assertion) instead of `:`.
        @test_broken (try P.Cone(A, b) isa P.Cone catch; false end)
        @test_throws MethodError redirect_stdout(() -> P.Cone(A, b), devnull)
        # BUG: even with `e` given, `new{T}(Nothing, Nothing, Nothing, A, b, e)` passes the type
        # `Nothing` (not `nothing`) as apex and puts A, b, e into the sign/A/b slots.
        @test_broken (try redirect_stdout(() -> P.Cone(A, b; e = [true, true]), devnull) isa P.Cone catch; false end)
        @test_throws MethodError redirect_stdout(() -> P.Cone(A, b; e = [true, true]), devnull)
    end

    @testset "isforward / flip / flip! on Cone" begin
        c = P.Cone([[1, 0], [0, -1]], [0, 0], [true, true])
        # BUG: isforward(::Cone) reads cone.properties, which the constructors never set
        # (UndefRefError); also its loop returns false when a ray IS forward (inverted test).
        @test_broken (try P.isforward(c) == false catch; false end)
        @test_throws UndefRefError P.isforward(c)

        f = P.flip(c)
        @test [coords(r) for r in f.rays] == [[1, 0], [0, 1]]
        @test f.openess == [true, false]          # openness toggled for the flipped ray
        @test f.sign === false                    # one flip -> sign changes
        @test c.openess == [true, true]           # original untouched
        ff = P.flip(P.Cone([[1, 0], [0, -1]], [0, 0], [true, true], false))
        @test ff.sign === true
        g = P.flip(P.Cone([[-1, 0], [0, -1]], [0, 0], [true, true]))
        @test g.sign === true && g.openess == [false, false]
        # BUG: the docstring documents flip!(cone), but only a non-mutating flip(cone) exists.
        @test_broken hasmethod(P.flip!, Tuple{P.Cone{Int}})
    end
end
