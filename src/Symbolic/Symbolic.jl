# alcyon.Symbolic: symbolic expressions (src/Symbolic, module file src/Symbolic/Symbolic.jl).
#
# Reorganized by mathematical concept (consolidation step 1). This module brings together the
# symbolic-expression code that was spread over the tree:
#
#  - value.jl        symbolic scalar `Value` (an expression with free and bound symbols).
#                    From İsmail Tapan's Polyhedral Omega implementation
#                    (https://github.com/ismltpn/POGA),
#                    packages/LinearAlgebra/PolyhedralOmega/src/Value.jl; its type piracy on
#                    Base.Expr / Base.Symbol was removed.
#  - expressions.jl  expression utilities (getSymbols, getIndices, getOperations, ...).
#                    From the `gizem` branch (Gizem Sungu), src/Types.jl; `symbols`,
#                    `substitute` from Value.jl of the Polyhedral Omega
#                    implementation (İsmail Tapan).
#  - piecewise.jl    piecewise / case structures (Constraint, CaseCondition, CaseValue,
#                    IndexSet, Case). From alcyon's src/Symbolics/Piecewise.jl (first appears in
#                    Sena Erdoğan's commit c74b82c, 2022; see CREDITS.md) merged with the
#                    near-duplicates of the `gizem` branch (Gizem Sungu), src/Structures.jl and
#                    the constructors of src/Init.jl, and the helper putUniqElement of
#                    src/Util.jl (Util.jl here until the concept-placement pass, 2026).
#
# The old module name `alcyon.Symbolics` is kept as an alias (`const Symbolics = Symbolic` in
# src/alcyon.jl). This module is not the Symbolics.jl package (which the `output = :symbolics`
# of Polyhedral Omega uses).
"""
    alcyon.Symbolic

Symbolic expressions: the symbolic scalar [`Value`](@ref) (an expression with free and bound
symbols, used e.g. for parametric cone apices), expression utilities (`symbols`, `substitute`,
`evaluate`, `getSymbols`, `getIndices`, ...) and piecewise structures (`Constraint`,
`CaseCondition`, `CaseValue`, `IndexSet`, `Case`). See docs/src/Symbolic/index.md (the documentation).
"""
module Symbolic

    export Value, Case, IndexSet, Constraint, CaseCondition, CaseValue

    include("expressions.jl")
    include("value.jl")
    include("piecewise.jl")

    println("Using package Symbolic.")

end # module Symbolic
