# Tests of src/Geometry/cones.jl: Ray, PolyhedralCone, CombinationOfCones, elimination,
# fundamental parallelepipeds, generating functions, substitution (consolidation step 1).
# Authors of the tested code: İsmail Tapan (the cones of his Polyhedral Omega implementation,
# github.com/ismltpn/POGA) and Zafeirakis Zafeirakopoulos (consolidation step 1); tests written
# for alcyon (2026) by Zafeirakis Zafeirakopoulos, except the CombinationOfCones checks taken
# from the test/runtests.jl of that implementation (İsmail Tapan; marked below).

using Test
using alcyon
const AbstractAlgebra = alcyon.Algebra.AbstractAlgebra   # (not in the test environment)

const G = alcyon.Geometry
const Sy = (Value = alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ}, substitute = alcyon.Arithmetic.substitute)   # alcyon.Symbolic until 2026
using alcyon.Geometry: PolyhedralCone, Ray, CombinationOfCones

dirs(c) = [r.direction for r in c.rays]
ring(n) = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$(i)" for i in 1:n])

@testset "Geometry: cones" begin
    @testset "Ray: both call styles" begin
        r = Ray([1, 2])                                   # Polyhedral Omega style
        @test r isa Ray{Int} && r.direction == [1, 2] && r.apex == [0, 0]
        @test Ray([1, 2], [3, 4]).apex == [3, 4]
        @test Ray{Rational{Int}}([1, 2]).direction isa Vector{Rational{Int}}
        @test Ray{Int}(G.Point([3, 4])).direction == [3, 4]    # alcyon style (Point/Vertex)
        @test Ray{Int}([1, 1], G.Vertex([5, 5])).apex == [5, 5]
        @test Ray(G.Point([1, 2]), G.Vertex([0, 1])) == Ray([1, 2], [0, 1])
        @test Ray{Int}(Ray([1.0, 2.0])) == Ray([1, 2])
        @test_throws DimensionMismatch Ray([1, 2], [0])
        v = [1, 2]; rv = Ray(v); v[1] = 7
        @test rv.direction == [1, 2]                      # no aliasing of the input
        @test hash(Ray([1, 2])) == hash(Ray([1, 2]))
        @test Ray([1, 2]) * Sy.Value(2) == Ray([2, 4])
        @test sprint(show, Ray([1, 2])) == "Ray{::Int64} (1, 2) apex: (0, 0)"
    end

    @testset "Ray: flip, flip!, isforward, primitive" begin
        @test G.flip(Ray([1, -2], [5, 5])) == Ray([-1, 2], [5, 5])   # apex kept
        r = Ray([1, -2]); G.flip!(r)
        @test r.direction == [-1, 2]
        @test G.isforward(Ray([0, 3])) && !G.isforward(Ray([0, -3]))
        @test G.primitive(Ray([4, 6])) == Ray([2, 3])
        @test G.primitive(Ray([2.0, 4.0])).direction == [1.0, 2.0]
        @test G.primitive(Ray([2, 4], [1, 1])).apex == [1, 1]
    end

    @testset "PolyhedralCone: V-representation and canonical form" begin
        c = PolyhedralCone([[2, 0], [0, 3]], [0, 0], [true, false])
        @test c isa PolyhedralCone{Int}
        @test dirs(c) == [[0, 1], [1, 0]]                 # primitive and sorted
        @test c.openness == [false, true]                 # permuted along with the rays
        @test c.sign && c.apex == [0, 0]
        @test PolyhedralCone([[1, 0]], [0, 0]).openness == [false]   # default: closed
        @test PolyhedralCone([Ray([4, 2])], G.Vertex([1, 1])).apex == [1, 1]
        @test PolyhedralCone([[1, 0]], [1 // 2, 0]) isa PolyhedralCone{Rational{Int}}
        @test PolyhedralCone([[1.0, 0.0]], [0.0, 0.0], [true]) isa PolyhedralCone{Float64}
        @test_throws ArgumentError PolyhedralCone([[1, 0]], [0, 0], [true, false])
        @test G.vrep_matrix(PolyhedralCone([[1, 0], [1, 2]], [0, 0])) == [1 1; 0 2]
        @test occursin("PolyhedralCone{::Int64}", sprint(show, c))
        @test PolyhedralCone{Int} <: G.AbstractCone <: G.AbstractPolyhedron
        @test alcyon.Polyhedra.Cone === PolyhedralCone      # deprecated alias
    end

    @testset "PolyhedralCone: equality and hashing" begin
        a = PolyhedralCone([[1, 2], [1, 0]], [0, 0])
        b = PolyhedralCone([[2, 0], [3, 6]], [0, 0])
        @test a == b && hash(a) == hash(b)
        @test a == PolyhedralCone([[1, 2], [1, 0]], [0, 0], [false, false], false)   # sign ignored
        @test a != PolyhedralCone([[1, 2], [1, 0]], [0, 0], [true, false])
        @test a != PolyhedralCone([[1, 2], [1, 0]], [1, 0])
        @test a == PolyhedralCone{Sy.Value}([[1, 2], [1, 0]], [0, 0])
        @test length(Set([a, b])) == 1
    end

    @testset "PolyhedralCone: H-representation" begin
        c = PolyhedralCone([1 0; 0 1], [1, 2])            # x1 ≥ 1, x2 ≥ 2
        @test c isa PolyhedralCone{Int}
        @test c.apex == [1, 2] && dirs(c) == [[0, 1], [1, 0]]
        @test c.openness == [false, false] && c.e == [true, true]
        o = PolyhedralCone([1 0; 0 1], [1, 2]; e = [true, false])   # x2 > 2
        @test o.openness == [true, false]                 # the ray (0,1) is open
        h = PolyhedralCone([2 -1; 0 1], [1, 0])
        @test h isa PolyhedralCone{Rational{Int}} && h.apex == [1 // 2, 0]
        @test_throws ArgumentError PolyhedralCone([1 0 0; 0 1 0], [0, 0])
        @test_throws ArgumentError PolyhedralCone([1 1; 1 1], [0, 0])
        # lazily computed H-representation, and back
        v = PolyhedralCone([[1, 0], [1, 2]], [0, 0], [false, true])
        A, b, e = G.hrepresentation(v)
        @test A == [2 -1; 0 1] && b == [0, 0] && e == [true, false]
        @test v.A === A                                   # cached
        @test PolyhedralCone(A, b; e = e) == v
    end

    @testset "PolyhedralCone: properties" begin
        c = PolyhedralCone([[1, 0], [1, 2]], [0, 0])
        @test G.issimplicial(c) && G.isfulldimensional(c) && G.ispointed(c)
        @test c.properties[G.simplicial]                  # cached
        @test !G.isfulldimensional(PolyhedralCone([[1, 0, 0], [0, 1, 0]], [0, 0, 0]))
        n = PolyhedralCone([[1, 0], [0, 1], [1, 1]], [0, 0])
        @test !G.issimplicial(n) && G.ispointed(n)
        @test !G.ispointed(PolyhedralCone([[1, 0], [-1, 0], [0, 1]], [0, 0]))
        @test G.ambient_dimension(c) == 2
        @test G.isforward(c)
        @test !G.isforward(PolyhedralCone([[1, 0], [0, -1]], [0, 0]))
    end

    @testset "PolyhedralCone: flip, flip!" begin
        c = PolyhedralCone([[1, 0], [0, -1]], [0, 0], [true, true])
        f = G.flip(c)
        @test dirs(f) == [[0, 1], [1, 0]] && f.openness == [false, true] && !f.sign
        @test G.isforward(f)
        @test dirs(c) == [[0, -1], [1, 0]]                # c unchanged
        G.flip!(c)
        @test c == f && !c.sign
    end

    @testset "EliminateLastCoordinate / EliminateCoordinates" begin
        S, (x,) = ring(1)
        gf(comb) = sum(alcyon.Algebra.to_fraction(G.generating_function(PolyhedralCone{Number}(c.rays, c.apex, c.openness, c.sign),
                       G.EnumerateFundamentalParallelepiped(PolyhedralCone{Number}(c.rays, c.apex, c.openness, c.sign)))) * k
                       for (c, k) in comb.cones)
        # {(t, t-1) : t ≥ 0} ∩ {y ≥ 0} projects to {1, 2, ...}
        res = G.EliminateLastCoordinate(PolyhedralCone([[1, 1]], [0, -1]))
        @test length(res) == 1
        @test first(res.cones[1]) == PolyhedralCone([[1]], [1])
        # {(t, 1-t) : t ≥ 0} ∩ {y ≥ 0} projects to {0, 1}: [0, ∞) - (1, ∞)
        res = G.EliminateLastCoordinate(PolyhedralCone([[1, -1]], [0, 1]))
        @test length(res) == 2
        @test any(p -> !first(p).sign && first(p).openness == [true], res.cones)
        @test gf(res) == (1 + x) // one(S)
        # EliminateCoordinates(c, 1) is EliminateLastCoordinate(c)
        @test G.EliminateCoordinates(PolyhedralCone([[1, -1]], [0, 1]), 1).cones == res.cones
    end

    @testset "EnumerateFundamentalParallelepiped" begin
        c = PolyhedralCone([[1, 0], [1, 2]], [0, 0])
        @test Set(G.EnumerateFundamentalParallelepiped(c)) == Set([[0, 0], [1, 1]])
        @test c.det == 2 && c.FP !== nothing              # cached
        o = PolyhedralCone([[1, 0], [1, 2]], [0, 0], [true, true])
        @test Set(G.EnumerateFundamentalParallelepiped(o)) == Set([[1, 1], [2, 2]])
        u = PolyhedralCone([[1, 0], [0, 1]], [0, 0])
        @test G.EnumerateFundamentalParallelepiped(u) == [[0, 0]]
        # shifted by a rational apex: the lattice points of [1/2, 3/2) x [0, 1)
        s = PolyhedralCone([[1, 0], [0, 1]], [1 // 2, 0])
        @test G.EnumerateFundamentalParallelepiped(s) == [[1, 0]]
        # Value entries are converted to numbers
        @test G.EnumerateFundamentalParallelepiped(PolyhedralCone{Sy.Value}([[1, 0], [1, 2]], [0, 0])) |> Set ==
              Set([[0, 0], [1, 1]])
    end

    @testset "generating function" begin
        S, (x1, x2) = ring(2)
        c = PolyhedralCone([[1, 0], [1, 2]], [0, 0])
        expected = (1 + x1 * x2) // ((1 - x1) * (1 - x1 * x2^2))
        # consolidation step 4: generating_function returns a RationalGeneratingFunction
        gf = G.generating_function(c)
        @test gf isa alcyon.Algebra.RationalGeneratingFunction
        @test gf == alcyon.Algebra.RationalGeneratingFunction([alcyon.Algebra.RationalTerm(
                  [[0, 0], [1, 1]], [1, 1], [[1, 0], [1, 2]])])
        @test alcyon.Algebra.to_fraction(gf) == expected
        @test alcyon.Algebra.to_fraction(G.generating_function(c, G.EnumerateFundamentalParallelepiped(c))) == expected
        neg = PolyhedralCone([[1, 0], [1, 2]], [0, 0], [false, false], false)
        @test G.generating_function(neg) == -gf
        @test alcyon.Algebra.to_fraction(G.generating_function(neg)) == -expected
        @test alcyon.Algebra.to_fraction(G.generating_function(neg, G.EnumerateFundamentalParallelepiped(neg))) == -expected
        str = G.generating_function(c; as_string = true)
        @test str == alcyon.Algebra.expression_string(G.generating_function(c, G.EnumerateFundamentalParallelepiped(c)))
        @test occursin("(1 - (x1^(1) * x2^(2)))", str)
        # the string of the Polyhedral Omega implementation's ComputeRationalFunctionStr, exactly
        # (consolidation step 4: produced from the generating function)
        @test str == "((x1^(0) * x2^(0)) + (x1^(1) * x2^(1)))/((1 - (x1^(1) * x2^(0))) * (1 - (x1^(1) * x2^(2))))"
        @test alcyon.Algebra.expression_string(G.generating_function(neg, G.EnumerateFundamentalParallelepiped(neg))) == "-(" * str * ")"
        # with given variables (the form of the Symbolics.jl version): here AbstractAlgebra fractions
        @test G.generating_function(c, [x1 // one(S), x2 // one(S)]) == expected
    end

    @testset "CombinationOfCones: cancellation" begin
        pos = PolyhedralCone([[1, 2], [1, 3]], [4, 3], [false, false], true)
        neg = PolyhedralCone([[1, 2], [1, 3]], [4, 3], [false, false], false)
        other = PolyhedralCone([[5, 2], [1, 3]], [4, 3], [true, false], true)
        comb = CombinationOfCones{Int}()
        @test isempty(comb)
        comb += pos; comb += pos
        @test comb.cones == [pos => 2]
        comb += neg
        @test comb.cones == [pos => 1]
        comb += neg
        @test isempty(comb)                               # cancelled
        comb += [other, neg]
        @test length(comb) == 2
        both = comb + comb
        @test Dict(both.cones) == Dict(other => 2, neg => 2)
        @test (both + (neg => 0)).cones == both.cones
    end

    # from packages/LinearAlgebra/test/polyhedral_omega.jl (the test/runtests.jl of İsmail Tapan's
    # Polyhedral Omega implementation; concept-placement pass: it tests only cones.jl): the
    # sequence with the negative cone kept (count 1, then 2) after the cancellation
    @testset "CombinationOfCones (Polyhedral Omega implementation's tests)" begin
        conepos = PolyhedralCone([[1, 2], [1, 3]], [4, 3], [false, false], true)
        coneneg = PolyhedralCone([[1, 2], [1, 3]], [4, 3], [false, false], false)
        coneother = PolyhedralCone([[5, 2], [1, 3]], [4, 3], [true, false], true)
        combination = CombinationOfCones{Int}()
        @test size(combination.cones, 1) == 0
        combination += conepos
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += conepos
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 2
        combination += coneneg
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += coneneg
        @test size(combination.cones, 1) == 0
        combination += coneneg
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 1
        combination += coneneg
        @test size(combination.cones, 1) == 1
        @test combination.cones[1][2] == 2
        combination += coneother
        @test size(combination.cones, 1) == 2
        @test combination.cones[1][2] == 2
    end

    @testset "generating function of a combination (concept-placement pass)" begin
        pos = PolyhedralCone([[1, 0], [0, 1]], [0, 0])
        neg = PolyhedralCone([[1, 0], [0, 1]], [1, 0], [false, false], false)
        comb = CombinationOfCones{Int}() + pos + neg       # the strip x1 = 0, x2 ≥ 0
        gf = G.generating_function(comb)
        items = G.cone_generating_functions(comb)
        @test length(items) == 2 && all(it -> it.fpp == G.EnumerateFundamentalParallelepiped(it.cone), items)
        @test gf == sum(it.count * it.gf for it in items)
        @test alcyon.Algebra.evaluate(gf, [1 // 2, 1 // 3]) == 3 // 2       # Σ x2^k at x2 = 1/3
        @test G.generating_function(comb; as_string = true) isa String
        # the zero function keeps the requested number of variables
        @test alcyon.Algebra.nvars(G.generating_function(CombinationOfCones{Int}(); nvars = 3)) == 3
        @test alcyon.Algebra.nvars(G.generating_function(CombinationOfCones{Int}())) == 0
    end

    @testset "MacmahonLifting (concept-placement pass: moved from alcyon.LinearAlgebra)" begin
        A = Sy.Value[1 1]
        b = Sy.Value[3]
        c = G.MacmahonLifting(A, b)
        @test c isa PolyhedralCone{Sy.Value}
        @test [r.direction for r in c.rays] == [[0, 1, 1], [1, 0, 1]]
        @test c.apex == [0, 0, -3]
        # the deprecated path
        @test alcyon.LinearAlgebra.MacmahonLifting === G.MacmahonLifting
    end

    @testset "symbolic apex and substitution" begin
        c = PolyhedralCone{Sy.Value}([[1, 0], [0, 1]], Sy.Value[:a, 0])
        @test c.apex[1].free == Set([:a])
        s = G.substitute_cone(c, Dict(:a => 2))
        @test s isa PolyhedralCone{Number}
        @test s == PolyhedralCone([[1, 0], [0, 1]], [2, 0])
        @test Sy.substitute(c, Dict(:a => 2)) == s
        # the symbol is carried through an elimination, then substituted
        # {(a + s, s - 1) : s ≥ 0} ∩ {y ≥ 0} projects to {a + 1, a + 2, ...}
        e = G.EliminateLastCoordinate(PolyhedralCone{Sy.Value}([[1, 1]], Sy.Value[:a, -1]))
        @test length(e) == 1
        ce = first(e.cones[1])
        @test ce.apex[1] isa Sy.Value && ce.apex[1].free == Set([:a])
        for a in 0:3
            sc = G.substitute_cone(ce, Dict(:a => a))
            @test sc.apex == [a + 1]
            @test G.EnumerateFundamentalParallelepiped(sc) == [[a + 1]]
        end
    end

    # from scripts/snf_errors.jl of the Symbolics.jl version of İsmail Tapan's Polyhedral Omega
    # implementation (concept-placement pass, 2026): a cone found by Polyhedral Omega for
    # A = [7 1 1; 1 2 2; 1 1 2], b = [10, 10, 10] on which its EnumerateFundamentalParallelepiped
    # threw; it no longer does (the apex is not a
    # lattice point: the openness TypeError fixed in consolidation step 1)
    @testset "fundamental parallelepiped of a cone with a rational apex (snf_errors.jl)" begin
        cone = PolyhedralCone{Number}([[2, 0, -1], [1, -13, 6], [1, 0, -7]], Number[10 // 13, 0, 60 // 13],
                                      [false, true, true])
        fpp = (try G.EnumerateFundamentalParallelepiped(cone) catch; nothing end)
        @test fpp isa Vector
        @test length(fpp) == 169            # |det| of the rays: the index of their lattice
        @test length(unique(fpp)) == 169
    end
end

