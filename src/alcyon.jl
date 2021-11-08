module alcyon

# Julia libraries that alcyon is using
using Symbolics
using Polyhedra

greet() = print("alcyon: a computational platform for algebra, combinatorics, geometry, number theory and optimization.")

# Submodules of alcyon
include("Geometry.jl")
using .Geometry

include("Polyhedra.jl")
using .Polyhedra

end # module
