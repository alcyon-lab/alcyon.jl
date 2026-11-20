# A matrix given by cases. Part of alcyon.LinearAlgebra.
# Authors: Zafeirakis Zafeirakopoulos (alcyon core: src/LinearAlgebra/SymbolicMatrix.jl), Gizem
# Sungu (gizem's Structures.SymbolicMatrix, `gizem` branch, src/Structures.jl: same fields, not a
# subtype of AbstractMatrix; merged into this one in consolidation step 1).
# Consolidation step 2: subtype of AbstractAlcyonMatrix (formerly the shadowing AbstractMatrix).
"""
    SymbolicMatrix(cases, m, n)

An `m × n` matrix given by cases (`alcyon.Symbolic.Case`).
"""
mutable struct SymbolicMatrix <: AbstractAlcyonMatrix
	cases:: Array{Symbolic.Case}
	m::Number
	n::Number
end
