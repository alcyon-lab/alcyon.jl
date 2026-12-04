# Test entry point of the root package `alcyon`.
#   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# Every test runs from here, in this environment (until the clean-up of 2026 XLVII-47's
# alternative Minkowski decomposition and chamber complex had a separate suite with its own
# environment; its tests are now in test/Geometry/chamber_complex.jl and
# minkowski_decomposition.jl).
# The tests of a module src/<M>/... are in the mirrored folder test/<M>/... (layout restructure
# of 2026; packages/<M>/test/ before), with a runtests.jl per module folder: e.g. test/Geometry/
# for alcyon.Geometry, test/Geometry/Curves/ for alcyon.Geometry.Curves. All of them are run
# from here, each in a fresh module, so that their top-level definitions do not collide.
# test/layout.jl checks the layout standard (test/ mirrors src/) and that every
# test/**/runtests.jl is reachable from here, and that the root of test/ holds only this runner,
# layout.jl, toplevel.jl (the root package src/alcyon.jl), integrity/, the scripts and the
# module folders.

using Test
using alcyon

# include the test file of a module (test/<M>/runtests.jl) in its own module
function include_isolated(path)
    m = Module(Symbol(replace(relpath(path, @__DIR__), r"[^A-Za-z0-9]" => "_")))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    Base.include(m, path)
    return nothing
end

@testset "alcyon" begin
    include(joinpath(@__DIR__, "toplevel.jl"))
    include(joinpath(@__DIR__, "layout.jl"))
    @testset "Citation (test/Citation)" begin
        include(joinpath(@__DIR__, "Citation", "runtests.jl"))
    end
    @testset "Certification (test/Certification)" begin
        include_isolated(joinpath(@__DIR__, "Certification", "runtests.jl"))
    end
    @testset "MathData (test/MathData)" begin
        include(joinpath(@__DIR__, "MathData", "runtests.jl"))
    end
    for (name, dir) in [
            ("Algebra (structures, Nemo wrappers, rational generating functions)", "Algebra"),
            ("Algebra.Polynomials (with sparse interpolation)", "Algebra/Polynomials"),
            ("Algebra.Polynomials.RootIsolation (with SLV, Milne)", "Algebra/Polynomials/RootIsolation"),
            ("Arithmetic (with the symbolic values Symbolic{D})", "Arithmetic"),
            ("Functions (piecewise definitions)", "Functions"),
            ("Geometry (points, lines, cones, polyhedra, fans, chamber complex, Minkowski decomposition, Polyhedra alias, Curves (PTOPO))", "Geometry"),
            ("LinearAlgebra (matrices, linear systems, Polyhedral Omega)", "LinearAlgebra"),
            ("LinearAlgebra.SmithNormalForm (vendored SmithNormalForm.jl)", "LinearAlgebra/SmithNormalForm"),
            ("Combinatorics (generating functions, LattE, GFPolyhedraArithmetic)", "Combinatorics"),
            ("Visualization (drawing data, SVG, curves, polytopes, cones, fans, decompositions)", "Visualization"),
            ("Optimization (integer optimization by Polyhedral Omega)", "Optimization"),
            ("ComputationGraphs (computation graph editor)", "ComputationGraphs"),
            ("AI (Autoencoder2, method selection)", "AI"),
        ]
        @testset "$name (test/$dir)" begin
            include_isolated(joinpath(@__DIR__, dir, "runtests.jl"))
        end
    end
end
