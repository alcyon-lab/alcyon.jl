module alcyon

abstract type Number end

include("Symbolics/Symbolics.jl")
using .Symbolics

include("LinearAlgebra/LinearAlgebra.jl")
using .LinearAlgebra

greet() = print("alcyon: a computational platform for algebra, combinatorics, geometry, number theory and optimization.")

end # module
