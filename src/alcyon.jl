module alcyon

export Undefined

greet() = print("alcyon: a computational platform for algebra, combinatorics, geometry, number theory and optimization.")

abstract type Undefined end

println(Undefined)

include("Geometry.jl")
using .Geometry


include("Polyhedra.jl")
using .Polyhedra

end # module
