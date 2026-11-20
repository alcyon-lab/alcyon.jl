# Tests of the code in packages/Geometry (alcyon.Geometry), one file per topic, each run in its
# own module (they define top-level helpers):
#   cones.jl                    cones (consolidation step 1)
#   polyhedra.jl                Polyhedron, Polytope, faces, Minkowski sums, normal fans (step 3)
#   minkowski_decomposition.jl  Minkowski decomposition, chamber complex (MinkowskiDecomposition)
#   ptopo.jl                    curves and PTOPO
# Points and lines are tested in test/core/geometry.jl, the old alcyon.Polyhedra API (Vertex,
# Ray, Cone) in test/core/polyhedra.jl; GFPolyhedraArithmetic has its own test folder. The
# alternative implementation in alternatives/ has its own test environment (see its README).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("cones.jl", "polyhedra.jl", "minkowski_decomposition.jl", "ptopo.jl")
    m = Module(Symbol("Geometry_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "Geometry/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end
