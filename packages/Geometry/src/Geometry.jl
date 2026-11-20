using CDDLib
using Polyhedra


module Geometry

    export Point, Line

    abstract type AbstractPoint end
    abstract type AbstractLine end


    include("Point.jl")
    include("Line.jl")

    # alcyon integration: subpackages in packages/Geometry (alcyon.Geometry.<X>)
    include("../MinkowskiDecomposition/src/MinkowskiDecomposition.jl")
    include("../GFPolyhedraArithmetic/src/GFPolyhedraArithmetic.jl")
    include("../PTOPO/src/PTOPO.jl")   # needs alcyon.Algebra.Polynomials.SLV (Algebra is loaded first)

    println("Using package Geometry.")
end # module
