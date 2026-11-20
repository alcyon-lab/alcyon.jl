module LinearAlgebra

    using ..Symbolic
    using ..Algebra


    include("LinearAlgebra/Matrix.jl")
    include("LinearAlgebra/LinearSystem.jl")
    include("LinearAlgebra/SymbolicMatrix.jl")

    # alcyon integration: subpackages in packages/ (alcyon.LinearAlgebra.<X>)
    import ..SmithNormalForm   # vendored SmithNormalForm.jl (MIT, Art); loaded in src/alcyon.jl before Geometry
    # Polyhedral Omega (POGA): uses the cones of alcyon.Geometry, which is loaded before this
    # module. Defines PolyhedralOmega, MacmahonLifting and the deprecated alias module POGA.
    include("../packages/LinearAlgebra/polyhedral_omega.jl")
    include("../packages/LinearAlgebra/POGASymbolic/POGASymbolic.jl")   # module POGASymbolic

    println("Using package Linear Algebra.")
end # module
