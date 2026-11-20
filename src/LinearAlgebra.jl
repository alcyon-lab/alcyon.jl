module LinearAlgebra

    using ..Symbolics
    using ..Algebra


    include("LinearAlgebra/Matrix.jl")
    include("LinearAlgebra/LinearSystem.jl")
    include("LinearAlgebra/SymbolicMatrix.jl")

    # alcyon integration: subpackages in packages/ (alcyon.LinearAlgebra.<X>)
    include("../packages/SmithNormalForm/src/SmithNormalForm.jl")   # vendored SmithNormalForm.jl (MIT, Art), used by POGA
    include("../packages/LinearAlgebra/PolyhedralOmega/src/POGA.jl")   # module POGA (see there)
    include("../packages/LinearAlgebra/POGASymbolic/src/POGA.jl")   # module POGASymbolic

    println("Using package Linear Algebra.")
end # module
