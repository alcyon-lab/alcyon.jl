using CDDLib
using Polyhedra


module Geometry

    export Point, Line

    abstract type AbstractPoint end
    abstract type AbstractLine end


    include("Point.jl")
    include("Line.jl")

    println("Using package Geometry.")
end # module
