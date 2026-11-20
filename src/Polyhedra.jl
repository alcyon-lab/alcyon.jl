module Polyhedra
    using ..Geometry
    # consolidation step 1: Vertex, Ray, the cones and AbstractPolyhedron are defined in
    # alcyon.Geometry (packages/Geometry/Vertex.jl, cones.jl) and re-exported here
    using ..Geometry: AbstractPolyhedron, AbstractCone, Vertex, Ray, PolyhedralCone,
        ConeProperty, simplicial, pointed, fulldimensional, forward,
        flip, flip!, isforward, primitive, vrep_matrix


    export Vertex, Polyhedron, Polytope, Cone, PolyhedralCone, Fan, Ray

    ##### Abstract Types
    include("../packages/Geometry/AbstractPolyhedralComplex.jl")

    abstract type AbstractPolytope end

    include("../packages/Geometry/Polyhedron.jl")
    include("../packages/Geometry/Polytope.jl")
  
    # deprecated name of Geometry.PolyhedralCone (alcyon's Cone, packages/Geometry/src/Cone.jl,
    # was merged into it)
    const Cone = PolyhedralCone
    include("../packages/Geometry/Fan.jl")

    println("Using package Polyhedra.")
end
