# Tests of the code in packages/Geometry (alcyon.Geometry), added in consolidation step 1.
# Points and lines are tested in test/core/geometry.jl, the old alcyon.Polyhedra API (Vertex,
# Ray, Cone) in test/core/polyhedra.jl; the Geometry subpackages (MinkowskiDecomposition,
# GFPolyhedraArithmetic, PTOPO) have their own test folders.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

include("cones.jl")
