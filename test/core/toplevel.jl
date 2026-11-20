# Tests for the core package `alcyon` (src/alcyon.jl): loading, submodules and exported names.
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/toplevel.jl

using Test
using alcyon

@testset "alcyon: package and submodules" begin
    @test alcyon isa Module
    for m in (:Symbolic, :Symbolics, :Algebra, :Arithmetic, :LinearAlgebra, :Geometry, :Polyhedra,
              :Combinatorics, :Optimization, :Citation, :AI)
        @test isdefined(alcyon, m)
        @test getfield(alcyon, m) isa Module
    end

    # exported names of each submodule
    @test issubset([:Case, :IndexSet, :Constraint], names(alcyon.Symbolics))
    @test issubset([:Associative, :Commutative, :HasInverses, :NeutralElement, :Operation,
                    :OperationProperty, :Semigroup, :Monoid, :Group, :AbstractSemigroup,
                    :AbstractMonoid, :AbstractGroup, :Ring, :Field, :AbstractRing,
                    :AbstractField, :AlgebraicStructure, :NN, :ZZ, :QQ, :RR, :CC],
                   names(alcyon.Algebra))
    @test issubset([:Point, :Line], names(alcyon.Geometry))
    @test issubset([:Vertex, :Polyhedron, :Polytope, :Cone, :Ray], names(alcyon.Polyhedra))
    @test :Autoencoder2 in names(alcyon.AI)
    # every exported name of every submodule is actually defined ...
    for m in (alcyon.Symbolic, alcyon.Algebra, alcyon.Arithmetic, alcyon.Algebra.Polynomials,
              alcyon.Algebra.Polynomials.RootIsolation, alcyon.Geometry, alcyon.AI)
        @test all(n -> isdefined(m, n), names(m))
    end
    # BUG: Polyhedra exports `Fan`, but the type defined in Fan.jl is `PolyhedralFan`.
    @test_broken isdefined(alcyon.Polyhedra, :Fan)
    @test isdefined(alcyon.Polyhedra, :PolyhedralFan)

    # names exported by submodules are visible in alcyon (they are `using`-ed)
    @test alcyon.ZZ === alcyon.Algebra.ZZ
    @test alcyon.Cone === alcyon.Polyhedra.Cone
    @test alcyon.Point === alcyon.Geometry.Point

    # greet() prints a banner
    out = mktemp(@__DIR__) do path, io
        redirect_stdout(() -> alcyon.greet(), io); close(io); read(path, String)
    end
    @test startswith(out, "alcyon: a computational platform")

    # module-level example data in src/alcyon.jl
    @test alcyon.A == [[1, 1, 1], [2, 1, 3], [0, 1, 2]]
    @test alcyon.b == [1, 2, 3]
    @test alcyon.e == [true, true, true]

    # Combinatorics / Optimization are placeholders
    @test isabstracttype(alcyon.Combinatorics.AbstractComplex)
    @test setdiff(names(alcyon.Optimization; all = true), [:Optimization, :eval, :include]) == []
end
