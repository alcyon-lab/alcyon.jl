module Polyhedra
    using ..Geometry


    export Vertex, Polyhedron, Polytope, Cone, Fan, Ray

    ##### Abstract Types
    include("../packages/Geometry/AbstractPolyhedron.jl")
    include("../packages/Geometry/AbstractPolyhedralComplex.jl")

    abstract type AbstractPolytope end
    abstract type AbstractCone end

    include("../packages/Geometry/Vertex.jl")
    include("../packages/Geometry/Ray.jl")

    include("../packages/Geometry/Polyhedron.jl")
    include("../packages/Geometry/Polytope.jl")
  
    include("../packages/Geometry/Cone.jl")
    include("../packages/Geometry/Fan.jl")

    println("Using package Polyhedra.")
end
