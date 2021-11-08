module Polyhedra

    include("Geometry.jl")
    using .Geometry

    export Vertex, Polyhedron, Polytope, Cone, Fan, Ray

    abstract type AbstractPolyhedron end
    abstract type AbstractPolytope end
    abstract type AbstractCone end
    abstract type PolyhedralComplex end

    include("Polyhedra/Vertex.jl")
    include("Polyhedra/Ray.jl")
    include("Polyhedra/Cone.jl")
    include("Polyhedra/Polyhedron.jl")
    include("Polyhedra/Polytope.jl")
    include("Polyhedra/Fan.jl")

end
