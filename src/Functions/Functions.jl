# alcyon.Functions (src/Functions): functions of alcyon.
#   piecewise.jl   piecewise (case) definitions: Constraint, CaseCondition, CaseValue, IndexSet,
#                  Case and their constructors (createConstraint, createCondition,
#                  createIndexSet, createCaseValue); conversions CaseValue <-> Symbolic{D}
# Created in 2026 (the owner's decision, Zafeirakis Zafeirakopoulos) for the piecewise
# structures, moved here with git mv from src/LinearAlgebra/piecewise.jl (before 2026,
# src/Symbolic/piecewise.jl of the dissolved alcyon.Symbolic). Authors of the code: alcyon's
# src/Symbolics/Piecewise.jl (first in Sena Erdoğan's commit c74b82c, 2022; see CREDITS.md) and
# Gizem Sungu (the gizem branch: src/Structures.jl, src/Init.jl, src/Util.jl).
#
# Loaded after alcyon.Arithmetic (the expression utilities getIndices, getSymbols and the
# symbolic values Symbolic{D}) and before alcyon.LinearAlgebra, whose SymbolicMatrix is a matrix
# given by cases. See docs/src/Functions/index.md (the documentation).

"""
    alcyon.Functions

Functions. Piecewise (case) definitions: a [`Case`](@ref) is a value ([`CaseValue`](@ref), an
expression with its free variables and bound constants) on an [`IndexSet`](@ref) (conditions
[`CaseCondition`](@ref), systems of [`Constraint`](@ref)s on the indices); built with
`createConstraint`, `createCondition`, `createIndexSet`, `createCaseValue`. The entries of
`alcyon.LinearAlgebra.SymbolicMatrix`.
"""
module Functions

    import ..Arithmetic
    # the expression utilities and the symbolic values of alcyon.Arithmetic
    using ..Arithmetic: Symbolic, getIndices, getSymbols

    include("piecewise.jl")

    println("Using package Functions.")
end # module Functions
