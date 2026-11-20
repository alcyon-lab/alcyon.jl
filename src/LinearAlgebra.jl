module LinearAlgebra

    using ..Symbolics
    using ..Algebra


    include("LinearAlgebra/Matrix.jl")
    include("LinearAlgebra/LinearSystem.jl")
    include("LinearAlgebra/SymbolicMatrix.jl")

    println("Using package Linear Algebra.")
end # module
