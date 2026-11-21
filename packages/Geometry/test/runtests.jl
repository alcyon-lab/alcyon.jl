# Tests of the code in packages/Geometry (alcyon.Geometry), one file per topic, each run in its
# own module (they define top-level helpers):
#   points.jl, lines.jl         Point, Vertex, Line (test/core/geometry.jl until the
#                               concept-placement pass)
#   cones.jl                    cones (consolidation step 1)
#   polyhedra.jl                Polyhedron, Polytope, faces, Minkowski sums, normal fans (step 3)
#   lattice_points.jl           Brion's generating function of a polytope, tangent cones, lattice
#                               points (in alcyon.Combinatorics until the concept-placement pass)
#   minkowski_decomposition.jl  Minkowski decomposition, chamber complex (MinkowskiDecomposition)
#   minkowski_alternatives.jl   the alternative methods (method = :normal_fan, :chamber,
#                               :subsets; XLVII-47), cross-checked with the default ones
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
          "minkowski_decomposition.jl", "minkowski_alternatives.jl", "compat.jl", joinpath("..", "Curves", "test", "runtests.jl"))
    m = Module(Symbol("Geometry_test_", replace(splitext(f)[1], r"[^A-Za-z0-9]" => "_")))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "Geometry/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
