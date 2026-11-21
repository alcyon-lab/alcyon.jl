# Tests of the code in packages/Geometry (alcyon.Geometry), one file per topic, each run in its
# own module (they define top-level helpers):
#   points.jl, lines.jl         Point, Vertex, Line (test/core/geometry.jl until the
#                               concept-placement pass)
#   cones.jl                    cones (consolidation step 1)
#   polyhedra.jl                Polyhedron, Polytope, faces, Minkowski sums, normal fans (step 3)
#   lattice_points.jl           Brion's generating function of a polytope, tangent cones, lattice
#                               points (in alcyon.Combinatorics until the concept-placement pass)
#   chamber_complex.jl          the chamber complex of a matrix (method = :walk, MinkowskiDecomposition;
#                               method = :subsets, XLVII-47, cross-checked with :walk; the file
#                               was minkowski_alternatives.jl until the clean-up of 2026)
#   minkowski_decomposition.jl  Minkowski decomposition (MinkowskiDecomposition; the methods
#                               :normal_fan and :chamber of XLVII-47, cross-checked with the
#                               default :type_cone)
#   compat.jl                   the old alcyon.Polyhedra API (Vertex, Ray, Cone) through the
#                               deprecated alias module of compat.jl (test/core/polyhedra.jl
#                               until the concept-placement pass)
# The nested module Curves (parametric curves, PTOPO, implicit curves) has its tests in
# Curves/test/runtests.jl, run at the end. The GFPolyhedraArithmetic alias module is tested in
# packages/Combinatorics/test/compat.jl.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("points.jl", "lines.jl", "cones.jl", "polyhedra.jl", "lattice_points.jl",
          "chamber_complex.jl", "minkowski_decomposition.jl", "compat.jl", joinpath("..", "Curves", "test", "runtests.jl"))
    m = Module(Symbol("Geometry_test_", replace(splitext(f)[1], r"[^A-Za-z0-9]" => "_")))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "Geometry/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
