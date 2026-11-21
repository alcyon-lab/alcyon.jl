# Tests for the core package `alcyon` (src/alcyon.jl): loading, submodules and exported names.
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). Was test/core/toplevel.jl until the
# concept-placement pass (2026), when the concept tests of test/core/ moved to
# packages/<Concept>/test/ (test/<Module>/ since the layout restructure of 2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/toplevel.jl

using Test
using alcyon

@testset "alcyon: package and submodules" begin
    @test alcyon isa Module
    for m in (:Symbolic, :Symbolics, :Algebra, :Arithmetic, :LinearAlgebra, :Geometry, :Polyhedra,
              :Combinatorics, :Visualization, :Optimization, :Citation, :MathData,
              :ComputationGraphs, :AI)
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
              alcyon.Algebra.Polynomials.RootIsolation, alcyon.Geometry, alcyon.Visualization,
              alcyon.ComputationGraphs, alcyon.AI)
        @test all(n -> isdefined(m, n), names(m))
    end
    # consolidation step 5: the vendored SmithNormalForm.jl lives in src/LinearAlgebra
    @test alcyon.LinearAlgebra.SmithNormalForm === alcyon.SmithNormalForm
    @test isdefined(alcyon.LinearAlgebra.SmithNormalForm, :smith)
    # Polyhedra exported `Fan`, but the type defined in Fan.jl was `PolyhedralFan`; `Fan` is now
    # the deprecated name of alcyon.Geometry.PolyhedralFan.
    @test isdefined(alcyon.Polyhedra, :Fan)   # fixed in consolidation step 3
    @test alcyon.Polyhedra.Fan === alcyon.Polyhedra.PolyhedralFan === alcyon.Geometry.PolyhedralFan
    @test isdefined(alcyon.Polyhedra, :PolyhedralFan)
    @test all(n -> isdefined(alcyon.Polyhedra, n), names(alcyon.Polyhedra))
    # consolidation step 3: the polyhedra types are those of alcyon.Geometry
    @test alcyon.Polyhedra.Polyhedron === alcyon.Geometry.Polyhedron
    @test alcyon.Polyhedra.Polytope === alcyon.Geometry.Polytope
    @test issubset([:Polyhedron, :Polytope, :PolyhedralFan, :normal_fan, :PolyhedralCone, :Curve],
                   names(alcyon.Geometry))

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

    # (the contents of Combinatorics and Optimization are tested in test/Combinatorics/ and
    # test/Optimization/)
    # the source tree: src/ holds the entry point and one folder per submodule, src/<M>/<M>.jl
    # (layout restructure of 2026; until then src/ held only alcyon.jl and the submodules were
    # in packages/)
    srcdir = joinpath(pkgdir(alcyon), "src")
    @test isfile(joinpath(srcdir, "alcyon.jl"))
    for e in filter(!=("alcyon.jl"), readdir(srcdir))
        @test isfile(joinpath(srcdir, e, e * ".jl")) && isdefined(alcyon, Symbol(e))
    end

    # every deprecated alias module says so in its docstring (listed in the root README)
    for (m, name) in [(alcyon, :Symbolics), (alcyon, :Polyhedra), (alcyon.Geometry, :PTOPO),
                      (alcyon.Geometry, :MinkowskiDecomposition), (alcyon.Geometry, :GFPolyhedraArithmetic),
                      (alcyon.LinearAlgebra, :POGA), (alcyon.Algebra.Polynomials, :SLV),
                      (alcyon.Algebra.Polynomials, :Milne), (alcyon.Algebra.Polynomials, :RootIsolationBranch),
                      (alcyon.ComputationGraphs, :CompGraphEditor)]
        @test getfield(m, name) isa Module
        @test occursin("Deprecated", string(Base.Docs.doc(Base.Docs.Binding(m, name))))
        @test occursin(string(name), read(joinpath(pkgdir(alcyon), "README.md"), String))
    end
end
