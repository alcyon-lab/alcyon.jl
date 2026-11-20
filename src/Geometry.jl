module Geometry

    export Point, Line

    abstract type AbstractPoint end
    abstract type AbstractLine end


    include("Geometry/Point.jl")
    include("Geometry/Line.jl")

    println("Using package Geometry.")
end # module
