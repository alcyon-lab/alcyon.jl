# Test entry point of the root package `alcyon`.
#   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# Components that need other environments have their own suites:
#   test/jl.sh --project=test/ml_optimal_method  test/ml_optimal_method/runtests.jl
#   test/jl.sh --project=test/minkdecomp         test/minkdecomp/runtests.jl
#     (the alternative Minkowski decomposition / chamber complex of XLVII-47 in
#      packages/Geometry/alternatives/, tests in packages/Geometry/alternatives/test/)
# The subpackages in packages/ have their tests in packages/.../<X>/test/runtests.jl; they are
# run from here. The newer ones (moved from modules/) each run in a fresh module, so that their
# top-level definitions do not collide.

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
    for f in ("toplevel.jl", "symbolics.jl", "algebra.jl", "linearalgebra.jl",
              "geometry.jl", "polyhedra.jl", "ai.jl")
        include(joinpath(@__DIR__, "core", f))
    end
    @testset "Citation (packages/Citation)" begin
        include(joinpath(@__DIR__, "..", "packages", "Citation", "test", "runtests.jl"))
    end
    @testset "MathData (packages/MathData)" begin
        include(joinpath(@__DIR__, "..", "packages", "MathData", "test", "runtests.jl"))
    end
    for (name, dir) in [
            ("Symbolic", "Symbolic"),
            ("Algebra (rational generating functions)", "Algebra"),
            ("Algebra.Polynomials (with sparse interpolation)", "Algebra/Polynomials"),
            ("Algebra.Polynomials.RootIsolation (with SLV, Milne)", "Algebra/Polynomials/RootIsolation"),
            ("Arithmetic", "Arithmetic"),
            ("Geometry (cones, polyhedra, fans, Minkowski decomposition, Curves (PTOPO))", "Geometry"),
            ("LinearAlgebra (Polyhedral Omega)", "LinearAlgebra"),
            ("LinearAlgebra.POGASymbolic", "LinearAlgebra/POGASymbolic"),
            ("Combinatorics (generating functions, LattE, GFPolyhedraArithmetic)", "Combinatorics"),
            ("ComputationGraphs.CompGraphEditor", "ComputationGraphs/CompGraphEditor"),
        ]
        @testset "$name (packages/$dir)" begin
            include_isolated(joinpath(PKGS, dir, "test", "runtests.jl"))
        end
    end
end
