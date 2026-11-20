module Polyhedra
    using ..Geometry


    export Vertex, Polyhedron, Polytope, Cone, Fan, Ray

    ##### Abstract Types
    include("../packages/Geometry/src/AbstractPolyhedron.jl")
    include("../packages/Geometry/src/AbstractPolyhedralComplex.jl")

    abstract type AbstractPolytope end
    abstract type AbstractCone end

    include("../packages/Geometry/src/Vertex.jl")
    include("../packages/Geometry/src/Ray.jl")

    include("../packages/Geometry/src/Polyhedron.jl")
    include("../packages/Geometry/src/Polytope.jl")
  
    include("../packages/Geometry/src/Cone.jl")
    include("../packages/Geometry/src/Fan.jl")

    println("Using package Polyhedra.")
end
