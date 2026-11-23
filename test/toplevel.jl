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
    for m in (:Algebra, :Arithmetic, :Functions, :LinearAlgebra, :Geometry, :Polyhedra,
              :Combinatorics, :Visualization, :Optimization, :Citation, :MathData,
              :ComputationGraphs, :AI)
        @test isdefined(alcyon, m)
        @test getfield(alcyon, m) isa Module
    end

    # exported names of each submodule
    @test issubset([:Case, :IndexSet, :Constraint], names(alcyon.Functions))   # alcyon.Symbolic until 2026
    @test :Symbolic in names(alcyon.Arithmetic) && alcyon.Symbolic === alcyon.Arithmetic.Symbolic
    @test !isdefined(alcyon, :Symbolics)          # the dissolved module's alias (2026)
    @test issubset([:Associative, :Commutative, :HasInverses, :NeutralElement, :Operation,
                    :OperationProperty, :Semigroup, :Monoid, :Group, :AbstractSemigroup,
                    :AbstractMonoid, :AbstractGroup, :Ring, :Field, :AbstractRing,
                    :AbstractField, :AlgebraicStructure, :NN, :ZZ, :QQ, :RR, :CC],
                   names(alcyon.Algebra))
    @test issubset([:Point, :Line], names(alcyon.Geometry))
    @test issubset([:Vertex, :Polyhedron, :Polytope, :Cone, :Ray], names(alcyon.Polyhedra))
    @test :Autoencoder2 in names(alcyon.AI)
    # every exported name of every submodule is actually defined ...
    for m in (alcyon.Algebra, alcyon.Arithmetic, alcyon.Functions, alcyon.LinearAlgebra, alcyon.Algebra.Polynomials,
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
    for (m, name) in [(alcyon, :Polyhedra), (alcyon.Geometry, :PTOPO),
                      (alcyon.Geometry, :MinkowskiDecomposition), (alcyon.Geometry, :GFPolyhedraArithmetic),
                      (alcyon.Algebra.Polynomials, :SLV),
                      (alcyon.Algebra.Polynomials, :Milne), (alcyon.Algebra.Polynomials, :RootIsolationBranch),
                      (alcyon.ComputationGraphs, :CompGraphEditor)]
        @test getfield(m, name) isa Module
        @test occursin("Deprecated", string(Base.Docs.doc(Base.Docs.Binding(m, name))))
        @test occursin(string(name), read(joinpath(pkgdir(alcyon), "README.md"), String))
    end
end

# The paths written in backticks in CREDITS.md, README.md, ToDo.md and docs/src/**/*.md exist at
# HEAD (review fix, 2026: several still named the locations of before the layout restructure).
# A path under src/, test/, docs/, benchmarks/, scripts/, data/ or ext/ must exist, unless it is
# one of HISTORICAL_PATHS: a path of an earlier stage or of an upstream repository, written as
# such ("formerly", "was", "until", "first in"), a generated file or a placeholder. Paths under
# packages/, modules/ or doc/ are history by construction (those folders are gone). A
# module-relative test or generator folder (`Curves/test/...`, `data_generators/`, the layout
# before 2026) is stale unless listed too.
const HISTORICAL_PATHS = Set([
    # the module alcyon.Symbolic, dissolved in 2026 (now src/Arithmetic/symbolic.jl, expressions.jl
    # and src/LinearAlgebra/piecewise.jl)
    "src/Symbolic/", "src/Symbolic/value.jl", "src/Symbolic/expressions.jl",
    "src/Symbolic/piecewise.jl", "test/Symbolic/", "test/Symbolic/expressions.jl",
    "test/Symbolic/piecewise.jl", "scripts/Symbolic/piecewise_demo.jl",
    # Polyhedral Omega in alcyon.Combinatorics, from the concept-placement pass to 2026 (since then
    # src/LinearAlgebra/polyhedral_omega.jl)
    "src/Combinatorics/polyhedral_omega.jl",
    # placeholders and generated files
    "src/.../X/X.jl", "src/A/B/", "src/A/B/B.jl", "docs/src/A/B/index.md",
    "docs/build/", "docs/build/index.html",
    # alcyon (gitlab alcyon-lab/alcyon.jl) before the consolidation, and its branches
    "src/Polyhedra.jl", "src/Algebra.jl", "src/Algebra/Structures.jl", "src/Algebra/Symbols.jl",
    "src/LinearAlgebra.jl", "src/Combinatorics.jl", "src/Combinatorics/Complex.jl", "src/AI.jl",
    "src/AI/Autoencoders.jl", "src/Optimization.jl", "src/Optimization/LinearOptimization.jl",
    "src/MathData.jl", "src/Symbolics/", "src/Symbolics.jl", "src/Symbolics/Piecewise.jl",
    "src/ml_optimal_method/combined.jl", "test/ml_optimal_method/", "src/MinkowskiDecomp/",
    "src/ChamberComplex/", "src/MinkowskiDecomp/MinkowskiDecomposition.jl",
    "src/MinkowskiDecomp/MinDecompChamber.jl", "src/ChamberComplex/ChamberComplex.jl",
    "test/minkdecomp/", "src/Types.jl", "src/Structures.jl", "src/Init.jl", "src/Util.jl",
    "src/Test.jl",
    # the root tests before the concept-placement pass, and the module test folders before the
    # layout restructure (relative to packages/<M>/)
    "test/core/", "test/core/ai.jl", "test/core/algebra.jl", "test/core/geometry.jl",
    "test/core/linearalgebra.jl", "test/core/polyhedra.jl", "test/core/symbolics.jl",
    "test/core/toplevel.jl", "test/minkowski_alternatives.jl", "alternatives/test/",
    "alternatives/test/runtests.jl", "data_generators/", "data_generators/branch/",
    "scripts/gizem_demo.jl", "scripts/Combinatorics/README-po-expr.md",
    # upstream repositories (İsmail Tapan's Polyhedral Omega implementation, MinkowskiDecomposition,
    # GFPolyhedraArithmetic, the SLV port)
    "src/Value.jl", "src/SubstituteUtils.jl", "src/CallableRationalFunction.jl",
    "src/MinkowskiDecompositionPolyhedra.jl", "src/MinkowskiDecomposition.jl",
    "src/ChamberComplex.jl", "src/Helpers.jl", "src/GFPolyhedraArithmetic.jl", "src/poly.jl",
    "src/upoly.jl",
])

@testset "paths in CREDITS.md, README.md, ToDo.md and docs/src exist" begin
    root = pkgdir(alcyon)
    tracked = split(readchomp(Cmd(`git ls-files`; dir = root)), '\n')
    dirs = Set{String}()
    for f in tracked, i in 1:count('/', f)
        push!(dirs, join(split(f, '/')[1:i], "/"))
    end
    exists(p) = (q = rstrip(p, '/'); q in tracked || q in dirs)
    pages = filter(f -> f in ("CREDITS.md", "README.md", "ToDo.md") ||
                        (startswith(f, "docs/src/") && endswith(f, ".md")), tracked)
    @test "CREDITS.md" in pages && length(pages) > 20
    current = ("src/", "test/", "docs/", "benchmarks/", "scripts/", "data/", "ext/")
    history = ("packages/", "modules/", "doc/")
    bad = String[]
    used = Set{String}()
    for page in pages
        text = replace(read(joinpath(root, page), String), r"```.*?```"s => "")
        for (i, line) in enumerate(split(text, '\n')), m in eachmatch(r"`([^`\s]+)`", line)
            p = String(m.captures[1])
            (occursin('/', p) && !occursin("://", p) && occursin(r"^[A-Za-z0-9_./-]+$", p)) || continue
            iscurrent = any(t -> startswith(p, t), current)
            if p in HISTORICAL_PATHS
                push!(used, p)
            elseif iscurrent && !exists(p)
                push!(bad, "$page: $p")
            elseif !iscurrent && !any(t -> startswith(p, t), history) &&
                   (occursin(r"(^|/)test/", p) || occursin("data_generators", p))
                push!(bad, "$page: $p (module-relative test / generator folder)")
            end
        end
    end
    @test isempty(bad) || (@info "paths that do not exist at HEAD (fix them, or add them to HISTORICAL_PATHS if the page names them as history)" bad; false)
    stale = sort!(collect(setdiff(HISTORICAL_PATHS, used)))
    @test isempty(stale) || (@info "HISTORICAL_PATHS entries no page uses any more" stale; false)
end
