# alcyon.LinearAlgebra (packages/LinearAlgebra): matrices, linear systems and Polyhedral Omega.
#   matrix.jl            placeholder matrix/vector types of alcyon
#   linear_system.jl     LinearSystem{coefficient domain, solution domain} and `solve`
#   symbolic_matrix.jl   SymbolicMatrix (a matrix given by cases)
#   polyhedral_omega.jl  Polyhedral Omega (POGA, İsmail Tapan)
#   POGASymbolic/        alcyon.LinearAlgebra.POGASymbolic
# Authors: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra.jl and
# src/LinearAlgebra/*.jl, moved here with git mv in consolidation step 2), Gizem Sungu
# (SymbolicMatrix), İsmail Tapan (POGA, POGASymbolic). See README.md.

"""
    alcyon.LinearAlgebra

Linear systems (`LinearSystem`, `solve`), the placeholder matrix types of alcyon,
`SymbolicMatrix`, Polyhedral Omega (`PolyhedralOmega`, `MacmahonLifting`) and the subpackage
`POGASymbolic`.
"""
module LinearAlgebra

    using ..Symbolic
    using ..Algebra
    import ..Algebra

    include("matrix.jl")
    include("linear_system.jl")
    include("symbolic_matrix.jl")

    # alcyon integration: subpackages in packages/ (alcyon.LinearAlgebra.<X>)
    import ..SmithNormalForm   # vendored SmithNormalForm.jl (MIT, Art); loaded in src/alcyon.jl before Geometry
    # Polyhedral Omega (POGA): uses the cones of alcyon.Geometry, which is loaded before this
    # module. Defines PolyhedralOmega, MacmahonLifting and the deprecated alias module POGA.
    include("polyhedral_omega.jl")
    include("POGASymbolic/POGASymbolic.jl")   # module POGASymbolic

    println("Using package Linear Algebra.")
end # module
