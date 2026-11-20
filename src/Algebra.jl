module Algebra

    include("Algebra/Structures.jl")
    include("Algebra/Symbols.jl")

    # alcyon integration: subpackages in packages/Algebra/Polynomials (alcyon.Algebra.Polynomials)
    include("../packages/Algebra/Polynomials/Polynomials.jl")
    

    println("Using package Algebra.")
end
