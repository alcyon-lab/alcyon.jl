module Geometry

    export Point, Ray, Line

    abstract type AbstractPoint end
    abstract type AbstractLine end


    include("Geometry/Point.jl")
    include("Geometry/Line.jl")

end # module
