module Polyhedra
    using ..Geometry


    export Vertex, Polyhedron, Polytope, Cone, Fan, Ray

    ##### Abstract Types
    include("Polyhedra/AbstractPolyhedron.jl")
    include("Polyhedra/AbstractPolyhedralComplex.jl")

    abstract type AbstractPolytope end
    abstract type AbstractCone end

    include("Polyhedra/Vertex.jl")
    include("Polyhedra/Ray.jl")

    include("Polyhedra/Polyhedron.jl")
    include("Polyhedra/Polytope.jl")
  
    include("Polyhedra/Cone.jl")
    include("Polyhedra/Fan.jl")

    println("Using package Polyhedra.")
end
