"""
    alcyon.Geometry

Geometry: points, lines, vertices; polyhedral cones (`PolyhedralCone`, `Ray`,
`CombinationOfCones`, elimination, fundamental parallelepipeds, generating functions; see
cones.jl); polyhedra and polytopes (`Polyhedron`, `Polytope`: H/V-representations with a
Polyhedra.jl backend, faces, containment, intersection, Minkowski sum); polyhedral fans and
normal fans; Minkowski decomposition and chamber complexes; rational parametric curves
(`Curve`). Nested modules: `PTOPO` (topology of plane curves), `GFPolyhedraArithmetic`, and the
deprecated alias `MinkowskiDecomposition`.
"""
module Geometry

    export Point, Line, Vertex, AbstractPolyhedron

    # used by cones.jl (consolidation step 1)
    using LinearAlgebra: diagm
    import LinearAlgebra
    import IterTools
    import AbstractAlgebra
    import CDDLib
    import Polyhedra                         # the Polyhedra.jl package (not alcyon.Polyhedra)
    const JuliaPolyhedra = Polyhedra         # the name used in cones.jl
    import ..SmithNormalForm                 # vendored, packages/SmithNormalForm
    import ..Symbolic
    using ..Symbolic: Value
    # consolidation step 3: `backend` of alcyon.Algebra, extended to polyhedra
    import ..Algebra: backend
    # used by minkowski_decomposition.jl, chamber_complex.jl and polyhedra_backend.jl (the code
    # of MinkowskiDecomposition, written with `using Polyhedra`; `rays`, `lines`, `dim` are
    # alcyon's own here and are called qualified, Polyhedra.rays, there)
    using LinearAlgebra: dot, norm
    using LinearAlgebraX: nullspacex
    using Polyhedra: HalfSpace, HyperPlane, conichull, hrep, removehredundancy!,
        removevredundancy!, halfspaces, allhalfspaces, points
    # used by curves.jl (consolidation step 3; formerly in PTOPO)
    using ..Algebra.Polynomials: MPoly, UPoly, QQRat, polyvar, vars, degree, coeff, coefficients,
        lcoeff, subs, resultant, prem, divide_exact, numer, isconstant, constant_value, evaluate,
        univariate, multivariate, primitive_part, leading_coefficient, mgcd
    using ..Arithmetic: RootOf, Box2D

    abstract type AbstractPoint end
    abstract type AbstractLine end


    include("Point.jl")
    include("Line.jl")

    # consolidation step 1: AbstractPolyhedron and Vertex are loaded here (before, by
    # alcyon.Polyhedra), because the cones need them; alcyon.Polyhedra re-exports them.
    include("AbstractPolyhedron.jl")
    include("Vertex.jl")
    include("cones.jl")              # PolyhedralCone, Ray, CombinationOfCones, ...

    # consolidation step 3
    include("polyhedra_backend.jl")  # Polyhedra.jl backend: DefaultLib, conversions
    include("polyhedra.jl")          # Polyhedron, Polytope (H/V), containment, ∩, Minkowski sum
    include("polytopes.jl")          # faces, f-vector
    include("fans.jl")               # PolyhedralFan, normal_fan
    include("minkowski_decomposition.jl")   # CalculateSummands, minkowski_decomposition, ...
    include("chamber_complex.jl")    # ChamberComplex, chamber_complex
    include("curves.jl")             # Curve, parametrization, make_proper (from PTOPO)

    """
        alcyon.Geometry.MinkowskiDecomposition

    Deprecated alias module (consolidation step 3): the code of the MinkowskiDecomposition
    subpackage (İsmail Tapan) is now part of alcyon.Geometry (minkowski_decomposition.jl,
    chamber_complex.jl, polyhedra_backend.jl). This module re-exports its old API.
    """
    module MinkowskiDecomposition
        using ..Geometry: CalculateSummands, ChamberComplex, VisualizeDecomposition, DefaultLib,
            BuildPolyhedraPolytope, BuildHyperPlanesAndHalfSpaces, GetRaysOfKernel,
            BuildOrthantCone, BuildUACone, GetAllFacesOfPolytope, GetEnclosingHyperPlaneIndices,
            CalculateLambdas, BuildSummandsFromUAb, BuildUAb, CalculateSumOfSummands,
            SelectPointInsideCone, GetFacetsOfCone, GetFacetNormalsOfCone, CompareCones,
            IsInsideAnotherCone, IsInsideAnotherCone2, RaysOfFacets, FindOuterFeasibleBs,
            BuildCleanUAb
        export CalculateSummands, ChamberComplex, VisualizeDecomposition
    end

    # alcyon integration: subpackages in packages/Geometry (alcyon.Geometry.<X>)
    include("GFPolyhedraArithmetic/src/GFPolyhedraArithmetic.jl")
    include("ptopo.jl")   # module PTOPO; needs alcyon.Algebra.Polynomials and alcyon.Arithmetic (loaded first)

    println("Using package Geometry.")
end # module
