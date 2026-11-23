# alcyon.LinearAlgebra (src/LinearAlgebra): matrices, linear systems, Smith normal form.
#   matrix.jl            placeholder matrix/vector types of alcyon
#   linear_system.jl     LinearSystem{coefficient domain, solution domain} and `solve`
#   piecewise.jl         piecewise structures: Constraint, CaseCondition, CaseValue, IndexSet,
#                        Case (the entries of a SymbolicMatrix; alcyon.Symbolic until 2026)
#   symbolic_matrix.jl   SymbolicMatrix (a matrix given by cases)
#   exact_linear_algebra.jl  exact conversion to Rational{BigInt} and rank over QQ (internal
#                        helpers of alcyon.Geometry; from Geometry/cones.jl, concept-placement pass)
#   SmithNormalForm/     alcyon.LinearAlgebra.SmithNormalForm, the vendored SmithNormalForm.jl
#                        (Art)
#   polyhedral_omega.jl  Polyhedral Omega (İsmail Tapan's implementation): `solve` on
#                        LinearSystem{ZZ,NN} and LinearSystem{Symbolic{ZZ},NN}; second loading
#                        stage, `_load_polyhedral_omega()`, called by src/alcyon.jl after
#                        alcyon.Geometry (whose cones it needs)
# Concept-placement pass (2026): Polyhedral Omega moved to alcyon.Combinatorics, the MacMahon
# lifting and the elimination to alcyon.Geometry (cones.jl); later in 2026 (the owner's
# decision: it solves a linear Diophantine system) it moved back here, as the second loading
# stage. `solve(::LinearSystem{ZZ,NN}, f, values)` (integer optimization) is a method added by
# alcyon.Optimization. The old path alcyon.LinearAlgebra.MacmahonLifting is a deprecated
# binding made by src/alcyon.jl. The module itself is loaded before alcyon.Geometry (with
# SmithNormalForm, which the cones use).
# Authors: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra.jl and
# src/LinearAlgebra/*.jl, moved here with git mv in consolidation step 2), Gizem Sungu
# (SymbolicMatrix), Art (SmithNormalForm.jl). See docs/src/LinearAlgebra/index.md (the documentation).

"""
    alcyon.LinearAlgebra

Linear systems (`LinearSystem`, `solve`), the placeholder matrix types of alcyon,
`SymbolicMatrix` and the Smith normal form (`SmithNormalForm`). Polyhedral Omega solves the
linear Diophantine systems `LinearSystem{ZZ,NN}` (`solve(S; output)`) and
`LinearSystem{Symbolic{ZZ},NN}` (a symbolic right-hand side, `solve(S, values; output)`);
integer optimization
over a `LinearSystem{ZZ,NN}` (`solve(S, f, values)`) in `alcyon.Optimization`.
"""
module LinearAlgebra

    import ..Arithmetic
    # the symbolic values (alcyon.Symbolic until 2026) and the expression utilities of the cases
    using ..Arithmetic: Symbolic, issymbolic, getIndices, getSymbols
    using ..Algebra
    import ..Algebra

    include("matrix.jl")
    include("linear_system.jl")
    include("piecewise.jl")        # Case, IndexSet, ... (alcyon.Symbolic until 2026)
    include("symbolic_matrix.jl")
    include("exact_linear_algebra.jl")   # _exact, _exact_matrix, _rank (used by alcyon.Geometry)

    # vendored SmithNormalForm.jl (Art), src/LinearAlgebra/SmithNormalForm (nested
    # module alcyon.LinearAlgebra.SmithNormalForm; until the concept-placement pass it was
    # included by src/alcyon.jl before Geometry)
    include("SmithNormalForm/SmithNormalForm.jl")

    """
        _load_polyhedral_omega()

    Second loading stage of this module (called once by `src/alcyon.jl`, after
    `alcyon.Geometry`, whose cones Polyhedral Omega needs): includes `polyhedral_omega.jl`, the
    methods of `solve` on `LinearSystem{ZZ,NN}` and `LinearSystem{Symbolic{ZZ},NN}` (2026: moved
    here from alcyon.Combinatorics, Polyhedral Omega solves a linear Diophantine system).
    """
    function _load_polyhedral_omega()
        Base.include(@__MODULE__, joinpath(@__DIR__, "polyhedral_omega.jl"))
        return nothing
    end

    println("Using package Linear Algebra.")
end # module
