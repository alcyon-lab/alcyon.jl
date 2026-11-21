# Test entry point of the root package `alcyon`.
#   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# One component needs another environment (packages it needs are not dependencies of alcyon)
# and has its own suite, run separately:
#   test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl
#     (the alternative Minkowski decomposition / chamber complex of XLVII-47 in
#      packages/Geometry/alternatives/; its environment is the Project.toml in that test folder)
# The subpackages in packages/ have their tests in packages/.../<X>/test/runtests.jl (since
# the concept-placement pass, 2026, also those that were in test/core/); all of them are run
# from here, each in a fresh module, so that their top-level definitions do not collide.
# test/layout.jl checks that every subpackage follows the layout standard and that
# every test suite is reachable from here (or listed above), and that test/ itself holds only
# this runner, layout.jl, toplevel.jl (the root package src/alcyon.jl), integrity/ and the
# scripts.

using Test
using alcyon

const PKGS = joinpath(@__DIR__, "..", "packages")
# include a subpackage test file in its own module
function include_isolated(path)
    m = Module(Symbol(replace(relpath(path, PKGS), r"[^A-Za-z0-9]" => "_")))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    Base.include(m, path)
    return nothing
end

@testset "alcyon" begin
    include(joinpath(@__DIR__, "toplevel.jl"))
    include(joinpath(@__DIR__, "layout.jl"))
    @testset "Citation (packages/Citation)" begin
        include(joinpath(@__DIR__, "..", "packages", "Citation", "test", "runtests.jl"))
    end
    @testset "MathData (packages/MathData)" begin
        include(joinpath(@__DIR__, "..", "packages", "MathData", "test", "runtests.jl"))
    end
    for (name, dir) in [
            ("Symbolic", "Symbolic"),
            ("Algebra (structures, Nemo wrappers, rational generating functions)", "Algebra"),
            ("Algebra.Polynomials (with sparse interpolation)", "Algebra/Polynomials"),
            ("Algebra.Polynomials.RootIsolation (with SLV, Milne)", "Algebra/Polynomials/RootIsolation"),
            ("Arithmetic", "Arithmetic"),
            ("Geometry (points, lines, cones, polyhedra, fans, Minkowski decomposition, Polyhedra alias, Curves (PTOPO))", "Geometry"),
            ("LinearAlgebra (matrices, linear systems)", "LinearAlgebra"),
            ("LinearAlgebra.SmithNormalForm (vendored SmithNormalForm.jl)", "LinearAlgebra/SmithNormalForm"),
            ("Combinatorics (generating functions, LattE, Polyhedral Omega, GFPolyhedraArithmetic)", "Combinatorics"),
            ("Visualization (drawing data, SVG, curves, polytopes, cones, fans, decompositions)", "Visualization"),
            ("Optimization (skeleton)", "Optimization"),
            ("ComputationGraphs (computation graph editor)", "ComputationGraphs"),
            ("AI (Autoencoder2, ML optimal method)", "AI"),
        ]
        @testset "$name (packages/$dir)" begin
            include_isolated(joinpath(PKGS, dir, "test", "runtests.jl"))
        end
    end
end
