# alcyon.LinearAlgebra (src/LinearAlgebra): matrices, linear systems, Smith normal form.
#   matrix.jl            placeholder matrix/vector types of alcyon
#   linear_system.jl     LinearSystem{coefficient domain, solution domain} and `solve`
#   symbolic_matrix.jl   SymbolicMatrix (a matrix given by cases)
#   exact_linear_algebra.jl  exact conversion to Rational{BigInt} and rank over QQ (internal
#                        helpers of alcyon.Geometry; from Geometry/cones.jl, concept-placement pass)
#   SmithNormalForm/     alcyon.LinearAlgebra.SmithNormalForm, the vendored SmithNormalForm.jl
#                        (Art)
# Concept-placement pass (2026): Polyhedral Omega (İsmail Tapan's implementation) computes
# the generating function of the lattice points of a polyhedron and is in alcyon.Combinatorics
# (src/Combinatorics/polyhedral_omega.jl), the MacMahon lifting and the elimination are in
# alcyon.Geometry (cones.jl); `solve(::LinearSystem{ZZ,NN})` is a method added by
# Combinatorics, and `solve(::LinearSystem{ZZ,NN}, f, values)` (integer optimization) one added
# by alcyon.Optimization (2026). The old path alcyon.LinearAlgebra.MacmahonLifting is a
# deprecated binding made by src/alcyon.jl. So this module no longer needs alcyon.Geometry and
# is loaded before it (with SmithNormalForm, which the cones use).
# Authors: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra.jl and
# src/LinearAlgebra/*.jl, moved here with git mv in consolidation step 2), Gizem Sungu
# (SymbolicMatrix), Art (SmithNormalForm.jl). See docs/src/LinearAlgebra/index.md (the documentation).

"""
    alcyon.LinearAlgebra

Linear systems (`LinearSystem`, `solve`), the placeholder matrix types of alcyon,
`SymbolicMatrix` and the Smith normal form (`SmithNormalForm`). Polyhedral Omega, which solves
`LinearSystem{ZZ,NN}` (`solve(S; output)`) and `LinearSystem{SymbolicZZ,NN}` (a symbolic
right-hand side, `solve(S, values; output)`), is in `alcyon.Combinatorics`; integer optimization
over a `LinearSystem{ZZ,NN}` (`solve(S, f, values)`) in `alcyon.Optimization`.
"""
module LinearAlgebra

    using ..Symbolic
    using ..Algebra
    import ..Algebra

    include("matrix.jl")
    include("linear_system.jl")
    include("symbolic_matrix.jl")
    include("exact_linear_algebra.jl")   # _exact, _exact_matrix, _rank (used by alcyon.Geometry)

    # vendored SmithNormalForm.jl (Art), src/LinearAlgebra/SmithNormalForm (nested
    # module alcyon.LinearAlgebra.SmithNormalForm; until the concept-placement pass it was
    # included by src/alcyon.jl before Geometry)
    include("SmithNormalForm/SmithNormalForm.jl")

    println("Using package Linear Algebra.")
end # module
