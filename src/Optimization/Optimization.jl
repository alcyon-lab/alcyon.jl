# alcyon.Optimization (src/Optimization): optimization in alcyon.
#   integer_optimization.jl  integer optimization over the non-negative integer solutions of a
#                            linear Diophantine system by Polyhedral Omega with an objective row:
#                            solve(::LinearSystem{ZZ,NN}, f, values), a method of
#                            alcyon.LinearAlgebra.solve (İsmail Tapan's Polyhedral Omega
#                            implementation; from alcyon.Combinatorics, 2026)
# Origin: src/Optimization.jl of alcyon (Zafeirakis Zafeirakopoulos; first in Sena Erdoğan's
# commit c74b82c, 2022, see CREDITS.md), which included src/Optimization/LinearOptimization.jl;
# the PO restructuring (2023) moved the latter to packages/Optimization/LinearOptimization.jl.
# Consolidation step 5 (2026): both on the standard layout (git mv): this module file and
# linear_optimization.jl, an empty placeholder of linear optimization, removed in 2026 when the
# module got its first content (integer_optimization.jl). The module defines no types: the
# complexes it was expected to hold are in alcyon.Geometry (complexes.jl; in
# alcyon.Combinatorics until the concept-placement pass).

"""
    alcyon.Optimization

Optimization. Integer optimization of a linear objective function `f·x` over the non-negative
integer solutions of a linear Diophantine system `S::LinearSystem{ZZ,NN}`:
`solve(S, f, values; output)` (a method of `alcyon.LinearAlgebra.solve`, exported here), the
generating functions of the solutions that also mark the value of `f·x`, by Polyhedral Omega
with an objective row (`alcyon.LinearAlgebra`, `alcyon.Geometry.MacmahonLifting`).
"""
module Optimization

    import ..LinearAlgebra: solve
    using ..LinearAlgebra: LinearSystem
    using ..Algebra: ZZ, NN, to_fraction, to_expression
    using ..Arithmetic: Symbolic   # the symbolic values (alcyon.Symbolic's Value until 2026)
    import ..Algebra
    using ..Geometry: MacmahonLifting, EliminateCoordinates, substitute_cone,
        cone_generating_functions, _signed_sum, _signed_sum_string,
        parametric_eliminate_coordinates, substitute_combination
    # Polyhedral Omega (src/LinearAlgebra/polyhedral_omega.jl): the system as inequalities, the
    # output forms; with a symbolic right-hand side, the checked system and its parameters
    using ..LinearAlgebra: _inequalities, _check_output, _symbolics_variables,
        _parametric_inequalities, _parameters, _check_assignment
    using ..Citation: cite       # the papers implemented here, cited inside the functions

    export solve

    include("integer_optimization.jl")

    println("Using package Optimization.")
end
