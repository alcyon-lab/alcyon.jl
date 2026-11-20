using CDDLib
using Polyhedra


"""
    alcyon.Geometry

Geometry: points, lines, vertices, polyhedral cones (`PolyhedralCone`, `Ray`,
`CombinationOfCones`, elimination, fundamental parallelepipeds, generating functions; see
cones.jl) and the subpackages MinkowskiDecomposition, GFPolyhedraArithmetic and PTOPO.
"""
module Geometry

    export Point, Line, Vertex, AbstractPolyhedron

    # used by cones.jl (consolidation step 1)
    using LinearAlgebra: diagm
    import IterTools
    import AbstractAlgebra
    import CDDLib
    import Polyhedra as JuliaPolyhedra       # the Polyhedra.jl package (not alcyon.Polyhedra)
    import ..SmithNormalForm                 # vendored, packages/SmithNormalForm
    import ..Symbolic
    using ..Symbolic: Value

    abstract type AbstractPoint end
    abstract type AbstractLine end


    include("Point.jl")
    include("Line.jl")

    # consolidation step 1: AbstractPolyhedron and Vertex are loaded here (before, by
    # alcyon.Polyhedra), because the cones need them; alcyon.Polyhedra re-exports them.
    include("AbstractPolyhedron.jl")
    include("Vertex.jl")
    include("cones.jl")        # PolyhedralCone, Ray, CombinationOfCones, ...

    # alcyon integration: subpackages in packages/Geometry (alcyon.Geometry.<X>)
    include("MinkowskiDecomposition/src/MinkowskiDecomposition.jl")
    include("GFPolyhedraArithmetic/src/GFPolyhedraArithmetic.jl")
    include("PTOPO/src/PTOPO.jl")   # needs alcyon.Algebra.Polynomials and alcyon.Arithmetic (loaded first)

    println("Using package Geometry.")
end # module
