# alcyon.LinearAlgebra (packages/LinearAlgebra): matrices, linear systems and Polyhedral Omega.
#   matrix.jl            placeholder matrix/vector types of alcyon
#   linear_system.jl     LinearSystem{coefficient domain, solution domain} and `solve`
#   symbolic_matrix.jl   SymbolicMatrix (a matrix given by cases)
#   polyhedral_omega.jl  Polyhedral Omega (POGA, İsmail Tapan)
#   POGASymbolic/        alcyon.LinearAlgebra.POGASymbolic
#   SmithNormalForm/     alcyon.LinearAlgebra.SmithNormalForm, the vendored SmithNormalForm.jl
#                        (Art, MIT); included by src/alcyon.jl before Geometry (step 5)
#   scripts/             polyhedral_omega_example.jl (POGA), README-po-expr.md (İsmail
#                        Tapan's run notes for the po-expr prototype)
# Authors: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra.jl and
# src/LinearAlgebra/*.jl, moved here with git mv in consolidation step 2), Gizem Sungu
# (SymbolicMatrix), İsmail Tapan (POGA, POGASymbolic). See doc/src/linearalgebra.md (the documentation).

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
    # vendored SmithNormalForm.jl (MIT, Art), packages/LinearAlgebra/SmithNormalForm; included by
    # src/alcyon.jl before Geometry (whose cones use it), bound here as its documented path
    import ..SmithNormalForm
    # Polyhedral Omega (POGA): uses the cones of alcyon.Geometry, which is loaded before this
    # module. Defines PolyhedralOmega, MacmahonLifting and the deprecated alias module POGA.
    include("polyhedral_omega.jl")
    include("POGASymbolic/POGASymbolic.jl")   # module POGASymbolic

    println("Using package Linear Algebra.")
end # module
